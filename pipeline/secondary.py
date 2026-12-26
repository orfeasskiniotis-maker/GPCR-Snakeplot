"""Helices, strands and disulfide bonds of an AlphaFold model, for the opened loops of the snake plot.

AlphaFold DB files already say which residues are helix and strand (worked out with DSSP),
so they are read from there. Disulfide bonds are not listed: two cysteines whose sulphur
atoms are within bonding distance count as one.

Adds to a receptor's JSON:
  ss           one letter per residue: H helix (alpha, 3-10 or pi), E strand, - anything else
  disulfides   [[residue number, residue number], ...]

Usage:  python secondary.py      updates every receptor in site/data/receptors from its model
(build_receptor.py does the same for each receptor it builds.)
"""
import json
from pathlib import Path

import gemmi

SITE = Path(__file__).parent.parent / "site"
S_S_MAX = 2.5   # A; a disulfide bond is about 2.05 A long


def secondary(model_path, length):
    """(ss, disulfides) of a single-chain AlphaFold model numbered 1, 2, 3...

    length: residues in the GPCRdb sequence. One model (OXER1) is of a form that starts 39
    residues later, so its numbers are shifted to the GPCRdb ones here.
    """
    block = gemmi.cif.read(str(model_path)).sole_block()
    chain = gemmi.make_structure_from_block(block)[0][0]
    shift = length - len(chain)
    ss = ["-"] * length
    for kind, first, last in block.find("_struct_conf.", ["conf_type_id", "beg_label_seq_id", "end_label_seq_id"]):
        letter = "H" if kind.startswith("HELX_RH") else "E" if kind.startswith("STRN") else None
        if letter:
            for i in range(int(first), int(last) + 1):
                ss[i - 1 + shift] = letter

    sulphurs = [(r.seqid.num + shift, r["SG"][0].pos) for r in chain if r.name == "CYS"]
    disulfides = [[a, b] for i, (a, p) in enumerate(sulphurs) for b, q in sulphurs[i + 1:] if p.dist(q) < S_S_MAX]
    return "".join(ss), disulfides


if __name__ == "__main__":
    for path in sorted((SITE / "data" / "receptors").glob("*.json")):
        data = json.loads(path.read_text())
        ss, disulfides = secondary(SITE / data["model"]["file"], len(data["residues"]))
        residues = data.pop("residues")   # keeps the long list last in the file
        data.update(ss=ss, disulfides=disulfides, residues=residues)
        path.write_text(json.dumps(data, indent=1))
