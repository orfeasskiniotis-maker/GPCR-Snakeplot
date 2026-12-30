"""Other names of every receptor, so that the search finds "serotonin", "GPR40" or "smoothened".

Adds "also" to each entry of site/data/index.json: the protein names and gene synonyms of UniProt,
without those that the entry shows anyway, and a few everyday names that UniProt does not list.

Usage:  python names.py     (batch_build.py runs it too)
"""
import json

import sources
from build_receptor import SITE_DATA

# Everyday names by GPCRdb family.
EVERYDAY = {
    "Adrenoceptors": ["Adrenaline receptor", "Noradrenaline receptor", "Epinephrine receptor", "Norepinephrine receptor"],
}


# And by class.
EVERYDAY_CLASS = {c: ["Smell receptor", "Odorant receptor"] for c in ("O1", "O2")}


def uniprot_names(entry):
    protein = entry["proteinDescription"]
    out = []
    for block in [protein.get("recommendedName", {})] + protein.get("alternativeNames", []):
        out += [block.get("fullName", {}).get("value")] + [s["value"] for s in block.get("shortNames", [])]
    out += [c["value"] for c in protein.get("cdAntigenNames", [])]
    for gene in entry.get("genes", []):
        out += [gene.get("geneName", {}).get("value")] + [s["value"] for s in gene.get("synonyms", [])]
    return [n for n in out if n]


def main():
    path = SITE_DATA / "index.json"
    index = json.loads(path.read_text())
    entries = sources.uniprot_names([r["accession"] for r in index])
    for r in index:
        shown = {r["gene"].lower(), r["name"].lower()}
        names = uniprot_names(entries[r["accession"]]) + EVERYDAY.get(r["family"], []) + EVERYDAY_CLASS.get(r["class"], [])
        r["also"] = [n for i, n in enumerate(names) if n.lower() not in shown and n not in names[:i]]
    path.write_text(json.dumps(index, indent=1, ensure_ascii=False))
    print(f"names for {len(index)} receptors")


if __name__ == "__main__":
    main()
