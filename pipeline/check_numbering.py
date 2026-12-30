"""Compare GPCRdb's helix numbers with where each helix really is in the AlphaFold model.

Every model is laid on the reference receptor of its class, leaving out what does not fit. Then each
TM helix is slid along itself: if it lies clearly better on the reference helix when its numbers are
moved by a few residues, the numbers and the model disagree. That can be a numbering mistake, or a helix
that really has another shape, so no number is changed: the receptor gets a note, shown under its plot.
The amino acid at position 50 helps to tell the two apart. In most receptors of a class it is the
same (P5x50 in class A), so where it has its usual one, the numbers are probably right.

Usage:  python check_numbering.py [table.csv]     (after building receptors; takes about half a minute)
"""
import collections
import csv
import json
import sys

import gemmi
import numpy as np

from build_receptor import REFERENCE, SITE_DATA
from corrections import NOTES
from superpose import fit_most

FAR = 4.0      # A, median distance above which a helix is not where its numbers say
REACH = 25     # how many residues to slide at most
FITS = 3.5     # A, the most that a helix may be off after sliding to say that it fits there
USUAL = 0.6    # part of a class that must share an amino acid to call it the usual one

LIKELY, SHAPE, UNCLEAR = "numbers likely off", "helix likely shaped differently", "unclear"


def load(entry):
    data = json.loads((SITE_DATA / "receptors" / f"{entry}.json").read_text())
    chain = gemmi.read_structure(str(SITE_DATA.parent / data["model"]["file"]))[0][0]
    return data, {r.seqid.num: np.array(r["CA"][0].pos.tolist()) for r in chain}


def numbers(data, helix):
    """{'5x50': 211, ...} of one helix."""
    return {r["generic"]: r["seq"] for r in data["residues"] if r["segment"] == f"TM{helix}" and r["generic"]}


def check(entry, reference):
    """[(helix, shift, distance as numbered, distance when moved by shift), ...] for the helices that are off."""
    (data, ca), (ref, ref_ca) = load(entry), reference
    pairs = [(h, ca[s], ref_ca[numbers(ref, h)[g]]) for h in range(1, 8) for g, s in numbers(data, h).items()
             if g in numbers(ref, h) and s in ca]
    helix, moving, fixed = (np.array(x) for x in zip(*pairs))
    r, t, _ = fit_most(moving, fixed, helix)
    out = []
    for h in range(1, 8):
        own, other = numbers(data, h), numbers(ref, h)
        shared = [(own[g], ref_ca[other[g]]) for g in own if g in other]

        def distance(shift):
            d = [np.linalg.norm(r @ ca[s + shift] + t - x) for s, x in shared if s + shift in ca]
            return float(np.median(d)) if len(d) > 8 else 99.0
        best = min(range(-REACH, REACH + 1), key=distance)
        if abs(best) >= 2 and distance(0) > FAR:
            out.append((h, best, distance(0), distance(best)))
    return data, out


def verdict(shift, after, usual_there):
    if after > FITS:
        return UNCLEAR
    return SHAPE if usual_there and abs(shift) < 7 else LIKELY   # no change of shape moves a helix by two turns


def note(entry, rows, reference):
    """What to say under the plot, or None. rows: the table rows of this receptor."""
    if len(rows) > 3:
        return (f"most helices of its AlphaFold model do not lie as in {reference}, so comparing it with other "
                "GPCRs in 3D is not reliable.")
    parts = [NOTES[entry]] if entry in NOTES else []
    for r in rows:
        helix, n = r["helix"], abs(r["shift"])
        parts.append({
            LIKELY: f"the numbers of {helix} may be {n} residues off, which is not corrected here. In the AlphaFold model "
                    f"{r['x50_by_model']}, not {r['x50_in_gpcrdb']}, sits where {helix[2]}x50 is in {reference}.",
            SHAPE: f"in the AlphaFold model {helix} lies about {n} residues away from its place in {reference}, though its "
                   f"{helix[2]}x50 ({r['x50_in_gpcrdb'][0]}) is the usual one. Its shape may differ.",
            UNCLEAR: f"in the AlphaFold model {helix} does not lie as in {reference}, so compare its numbers with care.",
        }[r["verdict"]])
    return " ".join(p if i == 0 else p[0].upper() + p[1:] for i, p in enumerate(parts)) or None


def main(path=None):
    index = json.loads((SITE_DATA / "index.json").read_text())
    genes = {r["entry"]: r["gene"] for r in index}
    references = {cls: load(entry) for cls, entry in REFERENCE.items()}
    results, at50 = [], collections.defaultdict(collections.Counter)
    for row in index:
        data, found = check(row["entry"], references[row["class"]])
        results.append((row, data, found))
        at50[row["class"]].update((r["generic"], r["aa"]) for r in data["residues"] if (r["generic"] or "").endswith("x50"))
    table = []
    for row, data, found in results:
        by_seq = {r["seq"]: r for r in data["residues"]}
        counts, size = at50[row["class"]], sum(r["class"] == row["class"] for r in index)
        rows = []
        for h, shift, before, after in found:
            own = numbers(data, h)
            x50 = own[f"{h}x50"]
            name = lambda s: f"{by_seq[s]['aa']}{s}"
            usual = [aa for (g, aa), n in counts.items() if g == f"{h}x50" and n >= USUAL * size]
            rows.append({"entry": row["entry"], "gene": row["gene"], "class": row["class"], "helix": f"TM{h}",
                         "shift": shift, "x50_in_gpcrdb": name(x50), "x50_by_model": name(x50 + shift),
                         "usual_x50": usual[0] if usual else "",
                         "distance_A": round(before, 1), "distance_if_moved_A": round(after, 1),
                         "helix_plddt": round(float(np.mean([by_seq[s]["plddt"] for s in own.values() if by_seq[s]["plddt"]]))),
                         "verdict": verdict(shift, after, by_seq[x50]["aa"] in usual)})
        table += rows
        text = note(row["entry"], rows, genes[REFERENCE[row["class"]]])
        if data.get("note") != text:
            out = SITE_DATA / "receptors" / f"{row['entry']}.json"
            fresh = {}
            for key, value in data.items():   # in the place where build_receptor.py puts it
                if key == "model" and text:
                    fresh["note"] = text
                if key != "note":
                    fresh[key] = value
            out.write_text(json.dumps(fresh, indent=1))
    for r in table:
        print(*r.values(), sep="\t")
    print(f"{len(table)} helices of {len({r['entry'] for r in table})} receptors")
    if path:
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, table[0])
            w.writeheader()
            w.writerows(table)


if __name__ == "__main__":
    main(*sys.argv[1:])
