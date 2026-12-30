"""Corrections to the downloaded data, for the few receptors where it is clearly wrong.

GPR85 and GPR173, TM5
    GPCRdb puts TM5 of these two about 40 residues too late, in the long loop after it: the residues
    it names are not a helix in the AlphaFold model, and its x50 is more than 50 A from where TM5 should be.
    Their close relative GPR27 has it in the right place, and the three sequences line up there without
    gaps, so TM5 and its generic numbers are taken over from GPR27.
    Checked against GPCRdb on 2026-12-30. Remove an entry once GPCRdb has corrected it.

OXER1, model numbers
    AlphaFold DB has the UniProt sequence of 384 residues, GPCRdb an older one with 39 more at the
    start. The model's residues are renumbered to match GPCRdb.

OR51E1, model numbers
    The other way round: the UniProt sequence has one more methionine at the start. It is taken out
    of the model and the rest renumbered by -1.
"""
import copy

import gemmi

# receptor -> (relative, segment, residue number here minus residue number in the relative)
SEGMENT_FROM = {
    "gpr85_human": ("gpr27_human", "TM5", 1),
    "gp173_human": ("gpr27_human", "TM5", 3),
}


# Shown under the plot of these receptors.
NOTES = {
    "gpr85_human": "TM5 is placed as in GPR27, because GPCRdb has it in the loop after it.",
    "gp173_human": "TM5 is placed as in GPR27, because GPCRdb has it in the loop after it.",
    "o51e1_human": "the AlphaFold model has one more residue at the start, which the GPCRdb sequence lacks, so it is left out here.",
    "oxer1_human": "the AlphaFold model lacks residues 1 to 39, which only the GPCRdb sequence has.",
}


def correct_residues(entry_name, residues, relative_residues):
    """GPCRdb's residue list, corrected. relative_residues(entry): the list of another receptor."""
    if entry_name not in SEGMENT_FROM:
        return residues
    relative, segment, shift = SEGMENT_FROM[entry_name]
    source = {r["sequence_number"] + shift: r for r in relative_residues(relative) if r["protein_segment"] == segment}
    first, last = min(source), max(source)
    wrong = [r["sequence_number"] for r in residues if r["protein_segment"] == segment]
    if min(wrong) <= last:
        raise ValueError(f"{entry_name}: GPCRdb changed its {segment}. Is the entry in corrections.py still needed?")
    after = next(r["protein_segment"] for r in residues if r["sequence_number"] == max(wrong) + 1)
    out = copy.deepcopy(residues)
    for r in out:
        n = r["sequence_number"]
        if n in source:
            r.update(protein_segment=segment, display_generic_number=source[n]["display_generic_number"])
        elif last < n <= max(wrong):   # what GPCRdb called TM5, and the rest of the loop
            r.update(protein_segment=after, display_generic_number=None)
    return out


# Columns of an AlphaFold mmCIF file that hold a residue number.
NUMBERS = {"_entity_poly_seq.": ["num"], "_ma_qa_metric_local.": ["label_seq_id"],
           "_pdbx_poly_seq_scheme.": ["auth_seq_num", "pdb_seq_num", "seq_id"],
           "_struct_conf.": ["beg_auth_seq_id", "beg_label_seq_id", "end_auth_seq_id", "end_label_seq_id"],
           "_struct_ref_seq.": ["pdbx_auth_seq_align_beg", "pdbx_auth_seq_align_end", "seq_align_beg", "seq_align_end"],
           "_atom_site.": ["label_seq_id", "auth_seq_id"]}


def numbered_like(model_path, sequence):
    """Path to the model with the residue numbers of `sequence`: the file itself, or a renumbered copy."""
    chain = gemmi.read_structure(str(model_path))[0][0]
    own = gemmi.one_letter_code([r.name for r in chain]).upper()
    if len(own) == len(sequence):
        return model_path
    shift = sequence.find(own)
    if shift < 0 and own.endswith(sequence):   # the model has more residues at the start
        shift = len(sequence) - len(own)
    elif shift < 0:
        raise ValueError(f"{model_path.name}: its sequence does not match the GPCRdb one")
    doc = gemmi.cif.read(str(model_path))
    block = doc.sole_block()
    for category, columns in NUMBERS.items():
        table, gone = block.find(category, columns), []
        for n, row in enumerate(table):
            for i, value in enumerate(row):
                if value not in ".?":
                    new = int(value) + shift
                    if new < 1 and len(columns) < 4:   # a residue that GPCRdb does not have
                        gone.append(n)
                        break
                    row[i] = str(max(new, 1))          # in the other two, columns are first and last residues
        for n in reversed(gone):
            table.remove_row(n)
    out = model_path.with_name(f"{model_path.stem}_renumbered.cif")
    doc.write_file(str(out))
    print(f"renumbered {model_path.name} by {shift:+d}")
    return out
