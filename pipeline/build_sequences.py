"""Collect every receptor's sequence into one small file.

The upload feature compares the sequence of a user's structure with all
receptors in the browser. Reading 387 receptor files for that would be 23 MB.

Writes:
  site/data/sequences.json   {"adrb2_human": "MGQPGNG...", ...}

Usage:  python build_sequences.py     (batch_build.py also runs it)
"""
import json
from pathlib import Path

SITE_DATA = Path(__file__).parent.parent / "site" / "data"


def main():
    out = {}
    for path in sorted((SITE_DATA / "receptors").glob("*.json")):
        residues = json.loads(path.read_text())["residues"]
        # Position in the string must equal the residue number, minus one.
        assert [r["seq"] for r in residues] == list(range(1, len(residues) + 1)), path.name
        out[path.stem] = "".join(r["aa"] for r in residues)
    (SITE_DATA / "sequences.json").write_text(json.dumps(out, indent=0))
    print(f"wrote {len(out)} sequences")


if __name__ == "__main__":
    main()
