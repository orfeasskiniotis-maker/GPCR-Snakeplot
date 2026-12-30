"""Build the data the page needs for one receptor.

Writes:
  site/data/receptors/<entry_name>.json   residues, generic numbers, pLDDT, metadata
  site/data/models/<AF id>.cif            the AlphaFold model, served next to the page

Usage:  python build_receptor.py adrb2_human
"""
import html
import json
import re
import sys
from pathlib import Path

import gemmi
import numpy as np

import sources
from corrections import NOTES, correct_residues, numbered_like
from generic_numbers import parse
from build_template import ca_coords, membrane_frame
from secondary import secondary
from superpose import superpose

# The receptor each class template was built from (and models are superposed on).
REFERENCE = {
    "A": "adrb2_human",    # β2-adrenoceptor
    "B1": "glp1r_human",   # GLP-1 receptor
    "B2": "agrl3_human",   # latrophilin 3 (ADGRL3)
    "C": "grm5_human",     # mGlu5
    "F": "smo_human",      # Smoothened
    "O1": "o51e2_human",   # OR51E2, the first olfactory receptor with a structure
    "O2": "or1a1_human",   # OR1A1, a well-studied one with a confident model
    "T2": "t2r46_human",   # TAS2R46
}


def class_of(receptor_class):
    """GPCRdb class name -> template key: 'Class A (Rhodopsin)' -> 'A', 'Class B1 (Secretin)' -> 'B1'."""
    for key in REFERENCE:
        if receptor_class.startswith(f"Class {key} "):
            return key
    raise ValueError(f"no template for {receptor_class!r} yet")

SITE_DATA = Path(__file__).parent.parent / "site" / "data"


def plain(name):
    """GPCRdb names contain HTML ('&beta;<sub>2</sub>'); keep text only."""
    return html.unescape(re.sub(r"<[^>]+>", "", name))


def end_helix8(residues):
    """GPCRdb stops numbering at 8x72, but calls what follows it helix 8 too in 19 olfactory receptors.
    Residues without a number have no place in the plot, so they count as the C-terminus here."""
    for r in reversed(residues):
        if r["protein_segment"] == "H8" and not r["display_generic_number"]:
            r["protein_segment"] = "C-term"
        elif r["protein_segment"] != "C-term":
            break


def build(entry_name):
    protein = sources.gpcrdb_protein(entry_name)
    residues = correct_residues(entry_name, sources.gpcrdb_residues(entry_name), sources.gpcrdb_residues)
    end_helix8(residues)
    model_path, af = sources.alphafold_model(protein["accession"])
    model_path = numbered_like(model_path, "".join(r["amino_acid"] for r in residues))

    # pLDDT sits in the B-factor column of AlphaFold models.
    chain = gemmi.read_structure(str(model_path))[0][0]
    plddt = {r.seqid.num: round(r["CA"][0].b_iso, 1) for r in chain}

    # Move the model onto the class reference so receptors can be overlaid in 3D.
    gpcr_class = class_of(protein["receptor_class"])
    model_name = f"{af['modelEntityId']}.cif"
    aligned = SITE_DATA / "models" / model_name
    aligned.parent.mkdir(parents=True, exist_ok=True)
    ref_entry = REFERENCE[gpcr_class]
    ref_model, _ = sources.alphafold_model(sources.gpcrdb_protein(ref_entry)["accession"])
    rmsd, n = superpose(model_path, residues, ca_coords(ref_model),
                        sources.gpcrdb_residues(ref_entry), aligned)
    print(f"superposed on {ref_entry}: RMSD {rmsd:.2f} A over {n} TM C-alphas")

    # Camera for the 3D viewer: membrane horizontal, outside up, TM1 on the
    # left and TM7 on the right, like the snake plot.
    _, _, x50, normal, centre, bundle = membrane_frame(residues, ca_coords(aligned))
    right = x50[7] - x50[1]
    right -= np.dot(right, normal) * normal
    right /= np.linalg.norm(right)
    view = {"target": np.round(bundle, 2).tolist(), "up": np.round(normal, 4).tolist(),
            "toward_camera": np.round(np.cross(right, normal), 4).tolist()}

    out_residues = []
    for r in residues:
        g = parse(r["display_generic_number"])
        out_residues.append({
            "seq": r["sequence_number"],
            "aa": r["amino_acid"],
            "segment": r["protein_segment"],
            "generic": g.key if g else None,           # template key, e.g. "3x50"
            "display": r["display_generic_number"],    # e.g. "3.50x50"
            "plddt": plddt.get(r["sequence_number"]),
        })

    ss, disulfides = secondary(aligned, len(out_residues))
    data = {
        "entry_name": entry_name,
        # GPCRdb has only the gene name for olfactory receptors, UniProt says "Olfactory receptor 1A1".
        "name": af["uniprotDescription"] if gpcr_class in ("O1", "O2") else plain(protein["name"]),
        "gene": (protein.get("genes") or [""])[0],
        "accession": protein["accession"],
        "class": protein["receptor_class"],
        "class_template": gpcr_class,
        "family": plain(protein["family"]),
        **({"note": NOTES[entry_name]} if entry_name in NOTES else {}),   # shown under the plot
        "model": {"file": f"data/models/{model_name}", "id": af["modelEntityId"],
                  "version": af["latestVersion"], "mean_plddt": af["globalMetricValue"], "view": view,
                  "superposed_on": ref_entry, "rmsd_A": round(rmsd, 2)},
        "ss": ss,                     # helix / strand per residue, see secondary.py
        "disulfides": disulfides,
        "residues": out_residues,
    }
    (SITE_DATA / "receptors").mkdir(parents=True, exist_ok=True)
    out = SITE_DATA / "receptors" / f"{entry_name}.json"
    out.write_text(json.dumps(data, indent=1))
    print(f"wrote {out} ({len(out_residues)} residues) and {model_name}")
    return data


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else "adrb2_human")
