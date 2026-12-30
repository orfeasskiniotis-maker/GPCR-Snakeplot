# GPCR3D (prototype)

793 human GPCRs: Class A 286 (NPY6R, a pseudogene without a
TM7, is skipped), B1 15, B2 28, C 22, F 11, O1 57 and O2 349
(the olfactory or smell receptors), T2 25. OR10J3 is skipped too, because its
sequence has no TM7. Five adhesion receptors
(CELSR1-3, ADGRG4, ADGRV1) have no full-length AlphaFold DB model and are
missing. Each class has its own template keyed by GPCRdb generic numbers.
For A, B1, C and F the helix heights and phases are averaged over
inactive-state experimental structures placed in the membrane by OPM (one per
receptor: A 64, B1 5, C 8, F 4). B2 and T2 have no usable inactive
structures, so their templates are measured on one AlphaFold model (ADGRL3,
TAS2R46) and the page says so under the plot. O1 and O2 are measured on the
models of OR51E2 and OR1A1 in the same way, but the height of their membrane
comes from the only olfactory structure in OPM (8F76, OR51E2). Every class has motif presets; the exceptions found on
individual receptors are listed in site/js/motifs.js. The site opens on
ADRB2. Tabs along the top hold the open receptors: click one to view
it, × to close it. **+ Add GPCR** is a pull-down with a search box that opens
another in a tab. Tick **Compare** on a tab to
compare up to four receptors of one class; untick to take one out (its tab
stays). The comparison is remembered while you view single receptors, and the
**Compare (n)** tab brings it back. The full list by ligand type and family is
at #all, a comparison at e.g. #adrb2_human+drd2_human. The opening
tabs are DEFAULT_TABS in site/js/tabs.js. Each receptor page is at
#<entry_name>, e.g. #adrb2_human.
Every page uses the same plot frame, so a residue with the same generic number
sits on the same spot on every receptor.

View modes: **Single**, **Side by side** (two plots, linked selection) and
**Overlay** (two to four receptors in the same template slots; three or four
are always overlaid). With two, a split bead means the amino acids differ. With
three or four, a bead has a letter only if all share it; hover to see each
residue. Loops are drawn in each receptor's own colour. "Compare" colouring: green if all compared
receptors have the same residue, yellow if all are similar, red if any differs.
In a comparison the 3D viewer shows the AlphaFold models superposed on their
shared TM C-alphas, one colour each, with a show/hide button per model.

**Upload structure** opens your own PDB or mmCIF files (also .gz). The page
compares each chain's sequence with all receptors, suggests the GPCR and lets you
change it. The **Structure** menu next to the name then lists the AlphaFold model
and your files for that GPCR: pick one to show it, tick Compare to compare it (also
two structures of one GPCR, such as active and inactive), or delete it. On the
plot, residues that are not resolved are pale and residues that differ from
the human sequence have a small diamond. In 3D, G proteins, nanobodies, fusion proteins,
ligands, lipids and water each have a show/hide button, and **Overlay AlphaFold**
adds the model in grey. See "Uploaded structures stay private" below.

Loops and termini start as boxes (**ECL2**, **N-term**...), as on GPCRdb. Click a box to open
that part and its **–** to close it, or use **Expand all** / **Collapse all**. An opened part shows
its real shape: helices as coils, strands as arrows, and flexible stretches
as a loose line. It is a tidy diagram, not a projection of the 3D path. For AlphaFold models, helices and
strands with a mean pLDDT below 70 are drawn as flexible. Parts of more than 60 residues first open as an outline of
symbols; click one to see its residues. In a comparison a click opens the part for every receptor, and an overlay draws
each one next to the others in its own colour. Selecting a residue, adding a highlight or
switching on a motif opens the box that hides it; a box you close again gets a coloured outline.

**Folded domains** in a long N- or C-terminus (79 receptors, such as the Venus flytrap of mGlu5) each get a shaded,
named block when that part is open, with the linkers as thin lines between them. Click a block to see its residues,
and its name to highlight the domain in 3D in the same colour. **Domain**, in the Colour row, colours all domains in the plot and in
3D. Uploaded structures use the borders of their GPCR. See "Domain borders" below.

**Disulfide**, in the Motifs row, draws every disulfide bond of the structure on screen as a gold line and
marks its cysteines, also in 3D. Loops that are closed stay closed: the line then ends at the box. The button is there
when a GPCR on screen has a bond.

Motif presets (E/DRY, ionic lock, CWxP, PIF, Na⁺ site, NPxxY)
ring their residues on the plot and select them in 3D; several can be on at
once. A dashed ring is a residue that is not the usual one of the motif: hover it to see which is expected. The button's own ring
is dashed too if a GPCR on screen departs from the motif. Each preset is a list of generic numbers with their usual
amino acids in site/js/motifs.js.

Colour modes: segment, pLDDT, hydrophobicity (Kyte-Doolittle), charge,
residue type, and compare. **Highlight**: type residues (113, D113, 110-120),
generic numbers (3x50, 3.50, 6x48-6x52) or segments (TM3, H8, ECL2), pick a
colour and add it as a group; groups also show in 3D and survive switching
receptor (generic numbers and segments carry over, residue numbers apply to
the receptor they were typed on). With the box empty, **Add** highlights the residues you clicked: a click
selects one, Shift-, Cmd- or Ctrl-click selects several. Clicking a selected or highlighted residue again clears
that residue only; the rest of its group stays. (Shift-click selects a highlighted residue without clearing it, to give
it another colour.) **Clear all** clears the highlights, the selection and the motifs. In 3D, the side chains of
selected and highlighted residues are sticks coloured by atom (oxygen red, nitrogen blue, sulphur yellow), with carbons
in the highlight colour or grey. The backbone is only drawn as the ribbon, and a glycine is a ball on it. Residues
near the selected one are thin, slightly see-through sticks, also side chains only, so hydrogen bonds to the backbone are not shown. **Export**: SVG, PNG (3x) and a CSV list of
the highlighted and motif residues.

Highlights and motifs are kept in the address after a `?` (site/js/link.js), so they survive a refresh and are part of a link, e.g.
`#adrb2_human?hl=e6375a:3x50,ECL2&motifs=dry`. Nothing about an uploaded file goes into it.

The search finds other names too, such as serotonin, GPR40 or beta2: the protein names and gene synonyms of UniProt
(pipeline/names.py).

A template-based snake plot (D3) sits next to the AlphaFold model (Mol*).
Hover a residue for its details; click it to select it and focus it in 3D; click a residue
in 3D to select it on the plot. The 3D view opens on the helices; **Whole model** zooms out to everything and **Helices** goes back.

## Layout

```
pipeline/                Python: download data and write static JSON
  sources.py             GPCRdb / AlphaFold DB downloads, cached in pipeline/cache/
  generic_numbers.py     "3.50x50" -> key 3x50, helix 3, position 50 (bulges: 2x551 -> 55.1)
  build_template.py      Class template: generic number -> fixed (x, y) slot
  experimental.py        Averages helix heights/phases over OPM-oriented structures
  secondary.py           Helices, strands and disulfide bonds of each AlphaFold model
  domains.py             Folded domains in the termini, from UniProt, TED and AlphaFold's PAE
  corrections.py         Fixes for the few receptors where the downloaded data is wrong
  build_receptor.py      One receptor's residues, pLDDT, model file and 3D camera
  superpose.py           Moves each model onto the class reference (Kabsch on TM C-alphas)
  batch_build.py         Every receptor of a class + site/data/index.json
  names.py               Other names of each receptor, for the search
  check_numbering.py     Finds helices whose numbers and AlphaFold model disagree, and notes it under the plot
  build_sequences.py     All sequences in one file, to recognise uploaded structures
site/                    Static website, no build step
  index.html, style.css
  js/main.js             routing (receptor / list), data loading, plot <-> 3D, toolbar
  js/tabs.js             the row of open receptors and which of them are compared
  js/picker.js           searchable pull-down used by the tab row
  js/index-page.js       searchable receptor list
  js/keys.js             names one structure of one GPCR, for the address and the tabs
  js/uploads.js          the user's structures: keep, remember, delete, turn into receptor data
  js/upload-dialog.js    the Upload structure window
  js/structure-menu.js   the Structure pull-down
  js/structure-file.js   read PDB / mmCIF, write mmCIF for the viewer
  js/align.js            match a chain to a GPCR, superpose it on the AlphaFold model
  js/layout.js           helix residues from template slots; boxes and opened parts around them
  js/loops.js            folds an opened loop or terminus into coils, arrows and loose lines
  js/domains.js          colours of the folded domains
  js/secondary.js        finds helices, strands and disulfides in uploaded structures
  js/snakeplot.js        SVG drawing and interaction (D3)
  js/viewer3d.js         Mol* viewer: load, focus, highlight, pick
  js/colors.js           segment, pLDDT and compare colours
  js/motifs.js           motif presets (generic numbers and usual residues per class)
  js/selection.js        parse the Highlight box into residues
  js/link.js             highlights and motifs in the address
  js/export.js           SVG / PNG / CSV export (inlines CSS so files look the same)
  data/                  output of the pipeline
  vendor/                d3 7.9, Mol* 4.18
```

## Run it

```
cd pipeline
pip install -r requirements.txt
python build_template.py adrb2_human A   # writes site/data/templates/classA.json
python build_receptor.py adrb2_human     # writes site/data/receptors/ and models/

cd ../site
python3 -m http.server 8000              # open http://localhost:8000
```

All Class A receptors at once (about 20 minutes and ~100 MB the first time,
cached after that; also writes site/data/index.json):

```
python build_template.py adrb2_human A
python build_template.py glp1r_human B1   # needs gpcrdb.org and opm-assets.storage.googleapis.com
python batch_build.py A
python batch_build.py B1      # adds B1 to the same index
# same for B2 (agrl3_human), C (grm5_human), F (smo_human), T2 (t2r46_human)
```

One receptor: `python build_receptor.py <entry_name>` (then re-run
batch_build.py, or add it to site/data/index.json by hand). Set GPCR_CACHE to
keep the download cache somewhere else. To change the size of the residues, change
BEAD in build_template.py and in site/js/loops.js (with the sizes next to it), run
`python build_template.py --redraw`, which needs no downloads, and raise the number in loadTemplate (main.js). A new class needs its own template and an
entry in REFERENCE (build_receptor.py) and CLASS_SLUG (batch_build.py).

## Domain borders

`python domains.py` works them out for every receptor and writes them into its JSON file. They are estimates. UniProt comes first (curated names), then
TED (cuts AlphaFold models into domains, with a CATH superfamily that is turned into a name). Residues that both leave out are
added to the domain they are packed with, judged by AlphaFold's predicted aligned error (PAE). The HormR domain
of four adhesion receptors is taken from a close relative by alignment. The tooltip of each domain names its sources. Choices to know about:

- The two lobes of a Venus flytrap are one domain, because TED separates them in some receptors only.
- GAIN-A is what TED or AlphaFold shows as folded right before UniProt's GAIN-B.
- Leucine-rich repeats are joined into one domain.
- Five regions are folded but no source names them: they are called "Domain".
- Short loops have no domains of their own. A single helix in a terminus is not counted, except the coiled coils in UniProt.

## Corrected data

pipeline/corrections.py holds the few places where the site differs from its sources on purpose; the page says so under the plot:

- GPR85 and GPR173: GPCRdb puts TM5 about 40 residues too late, in the loop after it. It is taken over from GPR27, a close relative.
- OXER1: AlphaFold DB has a sequence without the first 39 residues of the GPCRdb one, so the model is renumbered.

A model with an RMSD above 6 Å to its class reference is placed again without the helices that do not fit, if most residues do (GPR148).
The AlphaFold model of GPR160 does not fit in any way (12 Å), so its place in a 3D comparison means little.

In 35 receptors a helix of the AlphaFold model lies 2 or more residues away from where GPCRdb's numbers put it, compared with the class
reference (pipeline/check_numbering.py). It can be the numbers or the shape of the helix, so nothing is changed: a note under the plot says it.

## Uploaded structures stay private

Uploaded files can be confidential, so they never leave the browser:

- The site is static: there is no server to send a file to, and no code that sends one.
- A security policy in index.html (Content-Security-Policy) makes the browser refuse
  connections to any site but this one, also from the libraries.
- Files are kept in the page's memory and forgotten when it is closed or refreshed. Only with
  **Remember** ticked are they saved in the browser (IndexedDB). Anyone using that browser profile can
  then open them. Unticking it or pressing Delete removes the saved copy.
- The address and the page title never contain a file's name, only a random id, because
  both end up in the browser history. An address with such an id shows the
  AlphaFold model to anyone else.
- Exported images and tables do contain the name you gave the structure.

How a file is read: the chain is aligned to the GPCR by sequence, not by residue number,
so files with their own numbering work. The structure is then superposed on the GPCR's
AlphaFold model by its TM C-alphas. Residues that moved (such as TM6 in an active
structure) are left out of the fit, so they show as moved. pLDDT colouring is off for uploads.

## Hosting (GitHub Pages)

Live site: https://orfeasskiniotis-maker.github.io/GPCR-Snakeplot/

`.github/workflows/pages.yml` uploads the `site/` folder to GitHub Pages on
every push to `main` (no build step). One-time setup: Settings > Pages >
Source: **GitHub Actions**. All paths in the site are relative, so it works
under the `/GPCR-Snakeplot/` sub-path.

The AlphaFold models in `site/data/models/` (~270 MB, 793 files, largest
1.3 MB) are committed rather than fetched from AlphaFold DB at runtime: the
pipeline superposes every model onto its class reference, so the files differ
from the AlphaFold DB originals, and serving them from the same site avoids a
second server on first load. This sits well inside GitHub's limits (100 MB
per file, 1 GB per Pages site). Pipeline download caches (`pipeline/cache/`)
are not committed.

## Known simplifications

- Templates average only inactive-state structures that OPM has (its file
  store lacks many recent cryo-EM entries: about 100 Class A entries were
  skipped). B1 and F rest on 5 and 4 structures. B2 and T2 use one AlphaFold
  model each, with a membrane estimated from the model and assumed 30 Å thick.
  O1 and O2 use one model each, with the membrane of one active-state structure (8F76).
- GPCRdb stops numbering helix 8 at 8x72. What follows it counts as the C-terminus here (19 olfactory receptors).
- Helix tilt is ignored: every residue rises 1.5 Å, as in the roadmap.
- The angle formula carries the helix direction in θ as well as in y
  (θ = φ + 100° · d · (p − 50)); see build_template.py for why.
- Helices and strands of AlphaFold models come from the model files (DSSP). For uploads they are worked
  out in the browser from backbone hydrogen bonds, with help from the C-alpha path where those are
  unclear (common in cryo-EM). On 133 AlphaFold models this agrees with DSSP for 97.7% of residues.
  Only strands within the receptor chain count, not those paired with a peptide or G protein.
- When several structures of one GPCR are overlaid, the opened shape is that of the first one.

## Credits and licences

- Structures: [AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk)
  (Jumper et al. 2021, Nature 596:583; Varadi et al. 2024, NAR 52:D368),
  licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The
  model files here are modified: their coordinates are superposed onto a
  class reference model.
- Generic residue numbers, receptor families and segments:
  [GPCRdb](https://gpcrdb.org) (Pándy-Szekeres et al. 2023, NAR 51:D395).
- Membrane orientation of experimental structures: [OPM](https://opm.phar.umich.edu).
- Folded domains: [UniProt](https://www.uniprot.org) (CC BY 4.0), [TED, The Encyclopedia of Domains](https://ted.cathdb.info)
  (Lau et al. 2024, Science 386:eadq4946) and the predicted aligned error of AlphaFold DB.
- Sequences and accessions: [UniProt](https://www.uniprot.org).
- Libraries: [D3](https://d3js.org) (ISC) and [Mol*](https://molstar.org) (MIT).
