"""Folded domains in the loops and termini of each receptor, such as the Venus flytrap of mGlu5.

No single source has them all, so the borders are put together in this order:
  1. UniProt "Domain" and "Coiled coil" entries. They have curated names. Leucine-rich repeats are
     listed there one by one, and are joined into one domain here.
  2. TED (The Encyclopedia of Domains), which cuts AlphaFold models into domains and says which
     CATH superfamily each one looks like. TED_NAMES turns that into the name used for GPCRs.
  3. A close relative, for the HormR domain only: it is small and TED misses it in some receptors.
  4. AlphaFold's predicted aligned error (PAE): how sure it is of the position of one residue relative
     to another. Residues that both sources skip are added to the domain they are packed with, and
     a well-packed region that no source lists becomes a domain "without a name".

Borders are therefore estimates. Residues outside every domain are the linkers.

Adds to a receptor's JSON:
  domains   [{ label, name, segments: [[first, last], ...], sources: [...], plddt }, ...]
            in chain order. Two segments if something long is inserted into the domain.

Usage:  python domains.py      updates every receptor in site/data/receptors
(batch_build.py also runs it.)
"""
import itertools
import json
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices

import sources

RECEPTORS = Path(__file__).parent.parent / "site" / "data" / "receptors"
SURE = 70           # pLDDT; less certain residues do not start or extend a domain
PACKED = 6          # A; mean PAE below which residues count as packed together
MIN_NEW = 45        # confident residues needed for a domain that only PAE shows
NEAREST = 40        # packing is measured on this many residues of a domain, those with the lowest PAE
MIN_DOMAIN = 25     # shorter leftovers of a domain are dropped
MIN_PIECE = 18      # and so are shorter pieces
MAX_GAP = 30        # a longer stretch inside a domain that is not part of it splits it into segments
CONTEXT = 35        # residues on each side when a relative's domain is looked up

# label -> full name
NAMES = {
    "VFT": "Venus flytrap domain", "CRD": "Cysteine-rich domain", "LRR": "Leucine-rich repeat domain",
    "HBD": "Hormone-binding domain", "HormR": "Hormone receptor motif domain",
    "GAIN-A": "GAIN domain, subdomain A", "GAIN-B": "GAIN domain, subdomain B (with the cleavage site, GPS)",
    "Ig-like": "Immunoglobulin-like domain", "EGF-like": "EGF-like domain", "TSP": "Thrombospondin type-1 repeat",
    "CUB": "CUB domain", "CUB-like": "CUB-like domain", "PTX": "Pentraxin domain", "SEA": "SEA domain", "OLF": "Olfactomedin-like domain",
    "Lectin": "SUEL-type lectin domain", "C-lectin": "C-type lectin-like domain", "LDLa": "LDL receptor class A domain", "Sushi": "Sushi domain",
    "PLL": "PLL domain (pentraxin/laminin/neurexin-like)", "Cache": "Cache-like domain", "Coiled coil": "Coiled coil",
    "Domain": "Folded domain without a name",
}
# How a UniProt description starts -> label
UNIPROT_LABELS = {
    "GAIN-B": "GAIN-B", "EGF-like": "EGF-like", "TSP type-1": "TSP", "FZ": "CRD", "Ig-like": "Ig-like", "Pentraxin": "PTX",
    "SUEL-type lectin": "Lectin", "Olfactomedin-like": "OLF", "LDL-receptor class A": "LDLa", "CUB": "CUB", "SEA": "SEA",
    "Sushi": "Sushi", "ANF receptor": "VFT", "LRR": "LRR",   # also LRRNT and LRRCT
}
# (class or None for any, start of the CATH superfamily) -> label. The first match counts.
TED_NAMES = [
    ("B1", "4.10.1240.10", "HBD"), ("B2", "4.10.1240.10", "HormR"), ("B2", "2.10.70", "HormR"),
    ("B2", "2.60.220.50", "GAIN"), ("B2", "1.25.40", "GAIN-A"), ("F", "1.10.2000.10", "CRD"),
    ("C", "3.40.50.2300", "VFT"), ("C", "2.10.50", "CRD"), ("C", "3.30.450", "Cache"),
    (None, "3.80.10.10", "LRR"), (None, "2.60.40.10", "Ig-like"), (None, "2.10.25", "EGF-like"),
    (None, "3.30.70.960", "SEA"), (None, "2.60.120.740", "Lectin"), (None, "2.60.120.290", "CUB"),
    (None, "2.60.120.200", "PTX"), (None, "3.10.100.10", "C-lectin"), (None, "2.10.70.10", "Sushi"),
]
# TED domains without a superfamily, named after the published structures.
BY_HAND = {
    ("casr_human", 551): "CRD", ("gpc6a_human", 531): "CRD", ("grm8_human", 525): "CRD",
    ("agrg1_human", 30): "PLL",       # Salzman et al. 2016, Neuron 91:1292
    ("agrg6_human", 529): "HormR", ("agrg6_human", 583): "GAIN-A",   # Leon et al. 2020, Nat Commun 11:194
    ("agrb1_human", 45): "CUB-like",  # same place and fold as the CUB domain of ADGRB2 and ADGRB3
    ("agrl4_human", 120): "GAIN",
}
ONE_PER_CHAIN = {"VFT", "LRR", "GAIN-A", "GAIN-B", "HBD"}   # pieces with this label are one domain
MAY_GROW = {"VFT", "CRD", "LRR", "HBD", "GAIN-A"}           # and these take in residues packed with them
HORMR = [("agrl3_human", ("agrl1_human", "agrl2_human")), ("agrb3_human", ("agrb1_human", "agrb2_human")),
         ("agra2_human", ("agra3_human",))]                 # relative with a HormR domain in TED -> who takes it over


def residues_of(chopping):
    """'27-123_140-194' -> {27, ..., 123, 140, ..., 194}"""
    spans = [tuple(map(int, s.split("-"))) for s in chopping.split("_")]
    return {i for a, b in spans for i in range(a, b + 1)}


def runs(numbers, gap=1):
    """[[first, last], ...] of the stretches in a set of numbers, bridging gaps shorter than `gap`."""
    out = []
    for i in sorted(numbers):
        if out and i - out[-1][1] <= gap:
            out[-1][1] = i
        else:
            out.append([i, i])
    return out


def from_uniprot(features):
    """[(label, residues)]"""
    out = []
    for f in features:
        text = f["description"].split(";")[0]
        where = set(range(f["location"]["start"]["value"], f["location"]["end"]["value"] + 1))
        if f["type"] == "Coiled coil":
            out.append(("Coiled coil", where))
        elif f["type"] in ("Domain", "Repeat"):
            label = next((v for k, v in UNIPROT_LABELS.items() if text.startswith(k)), None)
            if label:   # without a label: the short repeats in ICL3 of DRD4, which have no fold
                out.append((label, where))
    return out


def ted_label(data, domain):
    first = min(residues_of(domain["chopping"]))
    if (data["entry_name"], first) in BY_HAND:
        return BY_HAND[data["entry_name"], first]
    return next((label for cls, cath, label in TED_NAMES
                 if cls in (None, data["class_template"]) and domain["cath_label"].startswith(cath)), "Domain")


def find_domains(data, hormr=None):
    """The domains of one receptor. hormr: residues of its HormR domain, if taken from a relative."""
    rs, entry = data["residues"], data["entry_name"]
    n = len(rs)
    accession = data["accession"]
    uniprot = sources.uniprot_entry(accession)
    if len(uniprot["sequence"]["value"]) != n:
        return []   # OXER1: GPCRdb and UniProt number it differently. It has no domains.
    membrane = {r["seq"] for r in rs if re.match(r"TM|H8", r["segment"])}
    free = {r["seq"] for r in rs} - membrane
    sure = {r["seq"] for r in rs if (r["plddt"] or 0) >= SURE} & free

    confidence = lambda where: np.mean([rs[i - 1]["plddt"] or 0 for i in where])

    found = []   # [{label, on: residues, sources}]; earlier ones win where they overlap
    taken = set()

    def add(label, where, source):
        where = (where & free) - taken
        same = next((d for d in found if d["label"] == label and label in ONE_PER_CHAIN), None)
        if same:
            same["on"] |= where
            same["sources"].add(source)
        elif len(where) >= (15 if label == "LRR" else MIN_DOMAIN):
            found.append({"label": label, "on": where, "sources": {source}})
        else:
            return
        taken.update(where)

    for label, where in from_uniprot(uniprot.get("features", [])):
        add(label, where, "UniProt")
    if hormr:
        add("HormR", hormr[1], hormr[0])
    for t in sources.ted_domains(accession):
        where = residues_of(t["chopping"])
        if max(where) > n or len(where & membrane) >= 20:   # another sequence version, or the 7TM bundle
            continue
        label = ted_label(data, t)
        if label == "GAIN":      # TED takes both halves together, UniProt has the second one
            b = next((d["on"] for d in found if d["label"] == "GAIN-B"), None)
            add("GAIN-A" if b else "GAIN-B", {i for i in where if not b or i < min(b)}, "TED")
            continue
        new = where - taken
        if label not in ONE_PER_CHAIN and len(new) < 0.6 * len(where):
            continue             # the same domain as in UniProt
        if label == "Domain" and (confidence(new) < SURE - 5 or len(new) < MIN_NEW):
            continue             # a tail or a single helix rather than a domain
        add(label, new, "TED")

    # What AlphaFold is sure of but no source lists.
    left = sure - taken
    if len(left) >= MIN_NEW and (found or len(max(chunks(left), key=len)) >= MIN_NEW):
        pae = sources.alphafold_pae(data["model"])
        if len(pae) == n:
            pae = (pae + pae.T) / 2
            between = lambda a, b: pae[np.ix_([i - 1 for i in a], [i - 1 for i in b])].mean()
            packing = lambda a, on: np.sort(pae[np.ix_([i - 1 for i in a], [i - 1 for i in on])].mean(axis=0))[:NEAREST].mean()
            helix = {i + 1 for i, s in enumerate(data["ss"]) if s == "H"}
            gain_b = next((d for d in found if d["label"] == "GAIN-B"), None)
            # Inside a domain, such as the second lobe of a Venus flytrap.
            for d in found:
                if d["label"] in ONE_PER_CHAIN & MAY_GROW:
                    inside = {i for i in left if min(d["on"]) < i < max(d["on"])}
                    if inside:
                        d["on"] |= inside
                        d["sources"].add("AlphaFold PAE")
                        left -= inside
                        taken |= inside
            for chunk in chunks(left):
                halved = False
                # Helices right before GAIN-B: its other half, if no source has it.
                if gain_b and 0 < min(gain_b["on"]) - max(chunk) < MAX_GAP:
                    start = next((a for a, b in runs(helix & set(chunk)) if b - a >= 8), None)
                    half = [i for i in chunk if start and i >= start]
                    if len(half) >= MIN_NEW:
                        add("GAIN-A", set(half), "AlphaFold PAE")
                        halved = True
                        chunk = [i for i in chunk if i < start]
                        if not chunk:
                            continue
                # Each window of residues goes to the neighbour it is packed with best.
                near = [d for d in found if d["label"] in MAY_GROW and not (halved and d["label"] == "GAIN-A") and not (d["label"] == "CRD" and "UniProt" in d["sources"])
                        and min(abs(i - j) for i in (chunk[0], chunk[-1]) for j in d["on"]) <= MAX_GAP]
                grown = set()
                for i in chunk:
                    window = [j for j in range(i - 3, i + 4) if j in left] if near else []
                    if not window:
                        continue
                    score, d = min(((packing(window, d["on"] & sure or d["on"]), k) for k, d in enumerate(near)))
                    if score < PACKED:
                        near[d]["on"].add(i)
                        near[d]["sources"].add("AlphaFold PAE")
                        grown.add(i)
                taken |= grown
                rest = [i for i in chunk if i not in grown]
                # In a loop such a region is a hairpin or the end of a TM helix, so only termini count.
                if min(membrane) < chunk[0] < max(membrane):
                    continue
                if len(rest) >= MIN_NEW and between(rest, rest) < PACKED and between(rest, membrane) > PACKED and \
                        len(helix & set(rest)) < 0.85 * len(rest):   # not one long helix
                    label = "HBD" if data["class_template"] == "B1" else "Domain"
                    add(label, set(rest), "AlphaFold PAE")

    out = []
    for d in found:
        others = taken - d["on"]
        segments = [s for s in runs(d["on"], MAX_GAP)]
        # Bridge a gap only if no other domain is in it.
        split = [part for a, b in segments for part in runs([i for i in range(a, b + 1) if i in d["on"] or i not in others])]
        split = [[a, b] for a, b in split if len(d["on"] & set(range(a, b + 1))) >= MIN_PIECE]
        if sum(b - a + 1 for a, b in split) < MIN_DOMAIN:
            continue
        scores = [rs[i - 1]["plddt"] for a, b in split for i in range(a, b + 1) if rs[i - 1]["plddt"] is not None]
        out.append({"label": d['label'], "name": NAMES[d['label']],
                    "segments": split, "sources": sorted(d["sources"], key=lambda s: (s != "UniProt", s != "TED", s)),
                    "plddt": round(float(np.mean(scores)), 1) if scores else None})
    out.sort(key=lambda d: d["segments"][0][0])
    # Two domains with the same name get a number.
    for label, same in itertools.groupby(sorted(out, key=lambda d: d["label"]), key=lambda d: d["label"]):
        same = list(same)
        if len(same) > 1:
            for k, d in enumerate(same, 1):
                d["label"] += f" {k}"
                d["name"] += f" {k}"
    return out


def chunks(numbers):
    """The residues in runs(), as lists without the residues in the gaps."""
    return [[i for i in sorted(numbers) if a <= i <= b] for a, b in runs(numbers, 15)]


def take_over(relative, data, where):
    """Residues of `data` that line up with residues `where` of a relative, or None if too different."""
    aligner = PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1, end_gap_score=0)
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a, b = (re.sub("U", "C", "".join(r["aa"] for r in d["residues"])) for d in (relative, data))
    pairs = [(i + 1, j + 1) for (p, q), (r, s) in zip(*aligner.align(a, b)[0].aligned) for i, j in zip(range(p, q), range(r, s))]
    hits = [(i, j) for i, j in pairs if i in where]
    same = sum(a[i - 1] == b[j - 1] for i, j in hits)
    return {j for _, j in hits} if same >= 0.35 * len(where) else None


def main():
    paths = {p.stem: p for p in sorted(RECEPTORS.glob("*.json"))}
    data = {k: json.loads(p.read_text()) for k, p in paths.items()}
    with ThreadPoolExecutor(6) as pool:   # download first, a few at a time
        list(pool.map(lambda d: (sources.uniprot_entry(d["accession"]), sources.ted_domains(d["accession"])), data.values()))

    taken_over = {}
    for relative, others in HORMR:
        if relative not in data:
            continue
        ted = next(d for d in sources.ted_domains(data[relative]["accession"]) if ted_label(data[relative], d) == "HormR")
        for k in others:
            where = k in data and take_over(data[relative], data[k], residues_of(ted["chopping"]))
            if where:
                taken_over[k] = (f"alignment with {data[relative]['gene']}", where)

    for k, d in data.items():
        domains = find_domains(d, taken_over.get(k))
        residues = d.pop("residues")   # keeps the long list last in the file
        d.update(domains=domains, residues=residues)
        paths[k].write_text(json.dumps(d, indent=1))
        if domains:
            print(d["class_template"], d["gene"], " | ".join(
                f"{x['label']} {'+'.join(f'{a}-{b}' for a, b in x['segments'])} [{', '.join(x['sources'])}; {x['plddt']}]" for x in domains))
    print(sum(bool(d["domains"]) for d in data.values()), "of", len(data), "receptors have folded domains")


if __name__ == "__main__":
    main()
