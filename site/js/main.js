// Page entry point.
//
// Tabs along the top hold the open receptors (tabs.js). The address hash says
// what is showing below them:
//   (no hash)       the first tab, so the site opens on a receptor
//   #adrb2_human    one receptor page: snake plot + 3D viewer
//   #adrb2_human+drd2_human   a comparison of 2 to 4 receptors of one class
//   #adrb2_human~k3x9q        a structure the user uploaded, by a random id (keys.js)
//   #all            every receptor, searchable; picking one opens it in a tab
// After a "?" it also holds the highlights and motifs that are on (link.js).
//
// A comparison is drawn in one of two ways:
//   side     one plot each, next to each other (two receptors)
//   overlay  two to four receptors drawn into the same template slots in one plot
// The receptors compared can also be structures of one GPCR, such as active and inactive.
// In both, the 3D viewer shows the models superposed, one colour per receptor.
import { createSnakePlot, bounds } from './snakeplot.js';
import { createViewer3D } from './viewer3d.js';
import { layoutPlot, partsOf, whereIs, PARTS } from './layout.js';
import { COMPARE_COLORS, PLDDT_BANDS, plddtColor, COMPARE_CLASSES, COMPARE_LABELS_MANY, CHARGE_CLASSES, TYPE_CLASSES, hydroScale } from './colors.js';
import { parseSelection, resolveSelection, tokenFor } from './selection.js';
import { addDomains, domainRange, domainSources, NO_DOMAIN } from './domains.js';
import { buildSvg, svgToPng, toCsv, saveFile } from './export.js';
import { motifsFor, inMotif, unlikeMotif, departures } from './motifs.js';
import { readState, writeState } from './link.js';
import { renderIndex } from './index-page.js';
import { createTabs, MAX_COMPARE } from './tabs.js';
import { entryOf, fileOf } from './keys.js';
import { createUploads } from './uploads.js';
import { createUploadDialog } from './upload-dialog.js';
import { createStructureMenu } from './structure-menu.js';
import { parseStructure, FileProblem } from './structure-file.js';

const hex = c => parseInt(c.slice(1), 16);
const getJSON = async url => {
  const r = await fetch(url);
  if (!r.ok) throw new Error(`${url}: ${r.status}`);
  return r.json();
};

// ------------------------------------------------------------------- data
const index = await getJSON('data/index.json');
const byEntry = new Map(index.map(r => [r.entry, r]));
const templates = {};
const receptorCache = new Map();

// Receptor data, one JSON file per receptor. A deployment can instead ship
// them in one file per class by setting window.RECEPTOR_BUNDLE to a URL
// with {class} in it, e.g. "data/bundle-{class}.json".
const bundles = {};
async function loadReceptor(entry) {
  if (!receptorCache.has(entry)) {
    receptorCache.set(entry, (async () => {
      if (window.RECEPTOR_BUNDLE) {
        const cls = byEntry.get(entry)?.class;
        bundles[cls] ??= getJSON(window.RECEPTOR_BUNDLE.replace('{class}', cls));
        return (await bundles[cls])[entry];
      }
      return getJSON(`data/receptors/${entry}.json`);
    })());
  }
  return receptorCache.get(entry);
}
async function loadTemplate(cls) {
  // The number is raised when the slots move, so that no browser combines an old, saved template with new scripts.
  templates[cls] ??= await getJSON(`data/templates/class${cls}.json?v=2`);
  return templates[cls];
}

// A receptor on screen is one structure of a GPCR: `rec.key` tells them apart (keys.js).
// Uploaded ones have the same shape as the JSON files, plus rec.upload (see uploads.js).
const uploads = createUploads();
await uploads.restore();
async function loadRecord(key) {
  const base = addDomains(await loadReceptor(entryOf(key)));
  base.key = base.entry_name;
  return fileOf(key) ? uploads.record(fileOf(key), base, () => loadCas(base.entry_name)) : base;
}
// {residue number: C-alpha position} of a GPCR's AlphaFold model, to place uploaded structures on it.
const casCache = new Map();
async function loadCas(entry) {
  if (!casCache.has(entry)) casCache.set(entry, (async () => {
    const r = await fetch((await loadReceptor(entry)).model.file);
    if (!r.ok) throw new Error(`AlphaFold model: ${r.status}`);
    return new Map(parseStructure(await r.text()).chains[0].residues.map(x => [x.num, x.ca]));
  })());
  return casCache.get(entry);
}
let sequences = null;
const loadSequences = () => (sequences ??= getJSON('data/sequences.json'));

// The names shown are plain text and can hold a file name: escapeHtml() them in HTML.
const gene = rec => rec.gene || rec.entry_name;
// Which structure it is, if that needs saying.
const structureName = rec => (rec.upload ? rec.upload.name
  : recs.some(x => x !== rec && x.entry_name === rec.entry_name) ? 'AlphaFold' : '');
const short = rec => gene(rec) + (structureName(rec) ? ` (${structureName(rec)})` : '');
const full = rec => `${rec.name} (${[gene(rec), structureName(rec)].filter(Boolean).join(', ')})`;

// --------------------------------------------------------------- state
const view = { mode: 'single', color: 'segment', label: 'aa', motifs: new Set(), custom: [] };   // toolbar choices
// view.custom: the user's highlight groups, [{id, text, color, tokens, removed}]. They
// are kept as typed and resolved again for each receptor shown. removed: tokens of the
// residues taken out of the group again by clicking them.
// view.mode follows from what is open: 'single' for one receptor, view.compareAs
// for two, and always 'overlay' for three or four.
view.compareAs = 'side';
// The loops and termini that are open, and in long ones the elements that show their residues
// (layout.js). Kept when switching GPCR, so the same loop can be looked at in each.
const opened = { parts: new Set(), elements: new Set() };
let recs = [];               // the receptors on screen: one, or the comparison
let A = null;                // recs[0]
let template = null, frame = null;
let plots = [], viewer = null;   // plots: one per receptor, or a single one in overlay

// The residue of `rec` that belongs with residue r of `from` (or null): the same generic
// number, or the same residue number if both are structures of one GPCR.
const counterpart = (r, from, rec) => (rec.entry_name === from.entry_name ? rec.residues.find(x => x.seq === r.seq)
  : r.generic && rec.residues.find(x => x.generic === r.generic)) || null;
const compareMode = () => recs.length > 1;
const colorOf = rec => tabs.colorOf(rec.key);

// The plot frame: the reference receptor's box, grown to fit those on screen. Using
// the same frame for every receptor keeps residues with the same generic
// number on the same spot on screen when you move between receptors.
async function computeFrame() {
  const ref = await loadReceptor(template.reference);
  return [ref, ...recs].map(rec => bounds(layoutPlot([rec], template, { parts: new Set() }).points, template.membrane_half_px))
    .reduce((a, b) => ({ x0: Math.min(a.x0, b.x0), x1: Math.max(a.x1, b.x1),
                         y0: Math.min(a.y0, b.y0), y1: Math.max(a.y1, b.y1) }));
}

// ---------------------------------------------------------------- tooltip
const tip = document.getElementById('tooltip');
function tipRow(r, rec, color) {
  const dot = color ? `<span class="dot" style="background:${color}"></span>` : '';
  const name = escapeHtml(short(rec));
  if (!r) return `<div class="row">${dot}<span class="muted">${name}: no residue here</span></div>`;
  const facts = [compareMode() ? name : '', r.segment, r.domain?.label, rec.upload ? '' : r.plddt == null ? 'not in the AlphaFold model' : `pLDDT ${r.plddt}`,
    r.missing ? 'not resolved in this structure' : '', r.mutation ? `${r.mutation}, differs from the human sequence` : '',
    r.fileNumber ? `${escapeHtml(r.fileNumber)} in your file` : ''].filter(Boolean);
  const unlike = activeMotifs().filter(m => inMotif(m, rec, r) && unlikeMotif(m, r)).map(m => `<div>${m.name}: usually ${unlikeMotif(m, r)} here</div>`);
  return `<div class="row">${dot}<b>${r.aa}${r.seq}</b> <span class="muted">${r.display || 'no generic number'}</span></div>
    <div class="muted">${facts.join(' · ')}</div>${unlike.join('')}`;
}
// rs: one residue (or null) per receptor on screen, in the order of recs.
function showTip(rs, event) {
  if (!rs?.some(Boolean)) { tip.hidden = true; return; }
  tip.innerHTML = rs.map((r, i) => tipRow(r, recs[i], compareMode() ? colorOf(recs[i]) : null)).join('');
  placeTip(event);
}
function showDomainTip(domain, event) {
  if (!domain) { tip.hidden = true; return; }
  const entry = domain.id.split('/')[0], rec = recs.find(x => x.entry_name === entry);
  tip.innerHTML = `<div><b>${escapeHtml(domain.name)}</b></div><div>${compareMode() ? `${escapeHtml(gene(rec))}, ` : ''}residues ${domainRange(domain)}</div>
    <div class="muted">Borders: ${escapeHtml(domainSources(domain))}${domain.plddt < 70 ? `<br>AlphaFold is not confident here (mean pLDDT ${domain.plddt})` : ''}</div>
    <div class="muted">Click the name to highlight it in 3D</div>`;
  placeTip(event);
}
function placeTip(event) {
  tip.hidden = false;
  const pad = 14;
  let x = event.clientX + pad, y = event.clientY + pad;
  const box = tip.getBoundingClientRect();
  if (x + box.width > innerWidth - 8) x = event.clientX - box.width - pad;
  if (y + box.height > innerHeight - 8) y = event.clientY - box.height - pad;
  tip.style.left = `${x}px`; tip.style.top = `${y}px`;
}

// On a touch screen no mouse leaves the residue, so the tooltip would stay where it was.
addEventListener('scroll', () => { tip.hidden = true; }, { passive: true, capture: true });

// -------------------------------------------------------------- selection
const selectionLabel = document.getElementById('selection-label');

// Fill the gaps: the residue with the same generic number in the other receptors.
function withCounterparts(rs) {
  const k = rs.findIndex(Boolean);
  return recs.map((rec, i) => rs[i] || (k < 0 ? null : counterpart(rs[k], recs[k], rec)));
}
// The same residues in the 3D viewer. With "Overlay AlphaFold", model 1 is the AlphaFold model of the receptor.
const targets3D = rs => [...rs.map((r, index) => ({ index, seq: r?.seq })),
  ...(overlaysAlphaFold() ? [{ index: 1, seq: rs[0]?.seq }] : [])];

// --------------------------------------------------- opening loops and termini
// Show the change in every plot. Side by side, they also get the same frame, so that the helices stay level.
function redrawParts() {
  if (plots.length > 1) {
    const all = [frame, ...plots.map(p => p.extent())];
    const shared = { x0: d3.min(all, b => b.x0), x1: d3.max(all, b => b.x1), y0: d3.min(all, b => b.y0), y1: d3.max(all, b => b.y1) };
    plots.forEach(p => p.set('frame', shared));
  } else plots.forEach(p => p.set('opened', opened));
  updatePartButtons();
  renderLegend();
  alignViewer();
}
const flip = (set, id) => { if (!set.delete(id)) set.add(id); };
const onPart = name => { flip(opened.parts, name); redrawParts(); };
const onElement = (...ids) => { ids.forEach(id => flip(opened.elements, id)); redrawParts(); };
const onDomain = (elements, open) => { elements.forEach(e => (open ? opened.elements.add(e.id) : opened.elements.delete(e.id))); redrawParts(); };

// Domains highlighted in 3D, by id (GPCR and name). Clicking a domain's name switches it.
const lit = new Set();
function onDomainName(domain) {
  flip(lit, domain.id);
  plots.forEach(p => p.set('lit', lit));
  paintDomains();
  if (lit.has(domain.id)) viewer?.zoomTo(recs.flatMap((rec, index) => rec.residues.filter(r => r.domain === domain).map(r => ({ index, seq: r.seq }))));
}
const pale = color => d3.rgb(d3.interpolateRgb('#ffffff', color)(0.45)).formatHex();
// Colour the models in 3D by domain, with everything else pale: all of them with the Domain button, else those that are lit.
function paintDomains() {
  if (!viewer) return;
  const all = view.color === 'domain';
  const any = recs.some(rec => rec.domains.some(d => lit.has(d.id)));
  recs.forEach((rec, index) => {
    const base = compareMode() ? colorOf(rec) : rec.upload && !all ? UPLOAD_COLOR : null;
    const shown = r => r.domain && (all || lit.has(r.domain.id));
    const colors = !all && !any ? null : new Map(rec.residues.map(r => [r.seq,
      hex(shown(r) ? r.domain.color : pale(base || (all ? NO_DOMAIN.edge : plddtColor(r.plddt))))]));
    viewer.paint(index, colors);
  });
}

const partsOnScreen = () => PARTS.filter(name => recs.some(rec => partsOf(rec, template).parts.has(name)));
function updatePartButtons() {
  const names = partsOnScreen();
  document.getElementById('expand-all').disabled = names.every(n => opened.parts.has(n));
  document.getElementById('collapse-all').disabled = !names.some(n => opened.parts.has(n));
}
document.getElementById('expand-all').addEventListener('click', () => { partsOnScreen().forEach(n => opened.parts.add(n)); redrawParts(); });
document.getElementById('collapse-all').addEventListener('click', () => { opened.parts.clear(); opened.elements.clear(); redrawParts(); });

// Open whatever hides these residues ([{ rec, seq }]). In the outline of a long part the elements
// open too, unless that would be very many beads: then the plot marks them instead.
const MANY_BEADS = 60;
function reveal(list) {
  const places = list.map(({ rec, seq }) => ({ rec, at: whereIs(rec, template, seq) })).filter(p => p.at);
  const before = opened.parts.size + opened.elements.size;
  places.forEach(({ at }) => opened.parts.add(at.part.name));
  const elements = new Set(places.filter(({ at }) => at.part.long).map(({ at }) => at.element));
  if (d3.sum(elements, e => e.residues.length) <= MANY_BEADS || elements.size === 1) elements.forEach(e => opened.elements.add(e.id));
  if (opened.parts.size + opened.elements.size !== before) redrawParts();
}
// Boxes stay closed for disulfide bonds: their lines end at the box.
const revealMotif = motif => !motif.bonds && reveal(recs.flatMap(rec => rec.residues.filter(r => inMotif(motif, rec, r)).map(r => ({ rec, seq: r.seq }))));

// The selected residues: a temporary mark, until they are added as a highlight or cleared. Each is
// a list with one residue (or null) per receptor on screen; the last one clicked is at the end.
let selection = [];
const sameResidues = (a, b) => a.some((r, i) => r && r === b[i]);

// A click on a residue, in the plot or in 3D.
//   on a new one            selects it, in place of what was selected
//   with Shift, Cmd, Ctrl   adds it to the selection, or takes it out
//   on a marked one         clears it: from the selection and from the highlights
function clickResidue(rs, event, { moveCamera = true } = {}) {
  rs = withCounterparts(rs);
  if (!rs.some(Boolean)) return;
  const several = event.shiftKey || event.metaKey || event.ctrlKey;
  const others = selection.filter(x => !sameResidues(x, rs));
  const wasSelected = others.length < selection.length;
  const wasHighlighted = !several && unhighlight(rs);
  hlStatus.textContent = '';
  if (wasSelected || wasHighlighted) { select(others); return; }
  select(several ? [...others, rs] : [rs], { moveCamera });
  reveal(rs.flatMap((r, i) => (r ? [{ rec: recs[i], seq: r.seq }] : [])));
}

// Show this selection everywhere: plots, 3D, label.
function select(list, { moveCamera = false } = {}) {
  selection = list;
  const seqs = selection.map(rs => rs.map(r => r?.seq));
  if (view.mode === 'overlay') plots[0].select(seqs);
  else plots.forEach((p, i) => p.select(seqs.map(x => [x[i]])));
  renderSelectionLabel();
  update3D({ moveCamera });
}
function renderSelectionLabel() {
  const fmt = r => (!r ? '–' : `${r.mutation || r.aa + r.seq}${r.missing ? ' (not resolved)' : ''}`);
  if (selection.length > 1) {
    const names = selection.map(rs => fmt(rs.find(Boolean))), most = 6;
    selectionLabel.textContent = `${names.length} selected: ${names.slice(0, most).join(', ')}${names.length > most ? '…' : ''}`;
    return;
  }
  const [rs] = selection, first = rs?.find(Boolean);
  selectionLabel.textContent = !rs ? '' : [...rs.map((r, i) => (compareMode() ? `${short(recs[i])} ${fmt(r)}` : fmt(r))),
    first.display || first.segment].join(' · ');
}

// The marks in the 3D viewer. Selected and highlighted residues are sticks coloured by atom, with
// carbons in the highlight colour or grey. Motifs are painted, except where that would hide the atoms' colours.
const CARBON_GREY = 0x8a93a3;
function update3D(options) {
  const groups = resolvedCustom().reverse();   // a later group wins, as in the plot
  const colorAt = (rec, seq) => groups.find(g => g.seqs.get(rec.key)?.has(seq))?.color;
  const atoms = new Map();   // "model/residue number" -> target
  const add = (index, seq, color) => atoms.set(`${index}/${seq}`, { index, seq, color: color ? hex(color) : CARBON_GREY });
  recs.forEach((rec, index) => new Set(groups.flatMap(g => [...g.seqs.get(rec.key)])).forEach(seq => add(index, seq, colorAt(rec, seq))));
  selection.flatMap(targets3D).filter(t => t.seq != null).forEach(({ index, seq }) => add(index, seq, colorAt(recs[index] || A, seq)));
  viewer?.show({ atoms: [...atoms.values()], tint: motifTargets().filter(t => !atoms.has(`${t.index}/${t.seq}`)),
    around: selection.length ? targets3D(selection.at(-1)) : [] }, options);
}

function hover(rs, event) {
  if (rs) rs = withCounterparts(rs);
  showTip(rs, event);
  viewer?.highlight(rs ? targets3D(rs) : null);
}

// ------------------------------------------------------------------ render
function renderHeader() {
  const el = id => document.getElementById(id);
  const link = (url, text) => `<a href="${url}" target="_blank" rel="noopener">${text}</a>`;
  const links = rec => [
    link(`https://gpcrdb.org/protein/${rec.entry_name}/`, 'GPCRdb'),
    link(`https://www.uniprot.org/uniprotkb/${rec.accession}`, `UniProt ${rec.accession}`),
    link(`https://alphafold.ebi.ac.uk/entry/${rec.accession}`, `AlphaFold ${(rec.base || rec).model.id}`)].join(' · ');
  // The page title goes into the browser history, so it never names an uploaded file.
  document.title = `${[...new Set(recs.map(compareMode() ? gene : rec => rec.name))].join(', ')} · GPCR3D`;
  structureMenu.show(recs.map(rec => rec.key));
  if (compareMode()) {
    el('receptor-name').textContent = recs.map(short).join(', ');
    el('receptor-gene').textContent = 'compared';
    el('crumb-path').textContent = A.class;
    el('receptor-meta').innerHTML = recs.map(rec => `<span class="meta-row">${dot(rec)}${escapeHtml(rec.upload ? short(rec) : rec.name)}: ${
      rec.upload ? escapeHtml(uploadSummary(rec)) : links(rec)}</span>`).join('');
    const reference = byEntry.get(template.reference)?.gene || template.reference;
    el('model-label').textContent = `${recs.some(rec => rec.upload) ? 'Structures' : 'AlphaFold models'}, superposed on ${reference} TM C-alphas`;
  } else {
    el('receptor-name').textContent = A.name;
    el('receptor-gene').textContent = A.gene;
    const meta = byEntry.get(A.entry_name);
    el('crumb-path').textContent = meta ? `${meta.ligand_type} › ${meta.family}` : '';
    el('receptor-meta').innerHTML = `${A.class} · ${links(A)}${A.upload ? `<br>${escapeHtml(uploadSummary(A))}` : ''}`;
    el('model-label').textContent = A.upload ? `Your structure: ${A.upload.name}, placed on the AlphaFold model (${A.upload.rmsd.toFixed(1)} Å over ${A.upload.used} TM C-alphas)`
      : `AlphaFold model ${A.model.id} v${A.model.version} · mean pLDDT ${A.model.mean_plddt.toFixed(1)}`;
  }
}
function uploadSummary(rec) {
  const { chain, resolved, differences: d } = rec.upload;
  return `Your file, chain ${chain}: ${resolved} of ${rec.residues.length} residues resolved. ` + (!d.length ? 'Same sequence as the human GPCR.'
    : d.length > 15 ? `${d.length} residues differ from the human sequence (is it another species?).`
    : `Differs from the human sequence at ${d.join(', ')}.`);
}
const dot = rec => `<span class="tab-dot" style="background:${colorOf(rec)}"></span>`;

// One <figure> with a caption and an empty <svg> per plot.
function makeFigures(captions) {
  const box = document.getElementById('plots');
  box.innerHTML = captions.map(c => `<figure class="plot-wrap"><figcaption class="caption">${c}</figcaption>
    <svg role="img"></svg></figure>`).join('');
  return [...box.querySelectorAll('svg')];
}

let plotRequest = 0;
async function renderPlots() {
  const request = ++plotRequest;
  const newFrame = await computeFrame();
  if (request !== plotRequest) return;   // another tab or mode was picked meanwhile
  frame = newFrame;
  document.body.className = `mode-${view.mode}`;
  const shared = { frame, color: view.color, label: view.label, motifs: activeMotifs(), custom: resolvedCustom(),
    opened, onPart, onElement, onDomain, onDomainName, onDomainHover: showDomainTip, lit };
  const caption = rec => `${dot(rec)}${escapeHtml(full(rec))}`;
  if (view.mode === 'overlay') {
    const [svg] = makeFigures([recs.map(caption).join(' &nbsp; ')]);
    svg.setAttribute('aria-label', `Snake plots of ${recs.map(short).join(', ')}, overlaid`);
    plots = [createSnakePlot(svg, A, template, { ...shared, partners: recs.slice(1), overlay: true, colors: recs.map(colorOf),
      onHover: hover, onClick: clickResidue })];
  } else {
    const svgs = makeFigures(recs.map(caption));
    plots = recs.map((rec, i) => {
      svgs[i].setAttribute('aria-label', `Snake plot of ${short(rec)}`);
      const only = ([r]) => recs.map((_, k) => (k === i ? r : null));   // this receptor's residue, in its place
      return createSnakePlot(svgs[i], rec, template, { ...shared, partners: recs.filter(x => x !== rec),
        onHover: (rs, event) => hover(rs && only(rs), event),
        onClick: (rs, event) => clickResidue(only(rs), event) });
    });
  }
  selection = [];
  renderSelectionLabel();
  renderTemplateNote();
  renderHeader();
  redrawParts();
}

// Line the top of the 3D panel up with the TM1, TM2... labels of the plot, and
// take the same amount off the bottom (style.css uses --viewer-inset for both).
// Measured, because the toolbar above the plot wraps differently at each width.
const plotPanel = document.querySelector('.plot-panel');
const layoutEl = document.querySelector('.layout');
function alignViewer() {
  const label = document.querySelector('#plots .helix-label');
  if (!label || !plotPanel.offsetParent) return;   // nothing drawn, or the list is showing
  // Only when plot and viewer sit next to each other, not when stacked.
  const beside = getComputedStyle(layoutEl).gridTemplateColumns.split(' ').length > 1;
  const inset = beside ? label.getBoundingClientRect().top - plotPanel.getBoundingClientRect().top : 0;
  layoutEl.style.setProperty('--viewer-inset', `${Math.round(inset)}px`);
  viewer?.resize();
}
new ResizeObserver(alignViewer).observe(plotPanel);

// Loading a model takes a moment, and Mol* must not run two loads at once. If
// something else is picked during a load, load again afterwards with the latest choice.
let stale3D = false, running3D = null;
function render3D() {
  stale3D = true;
  running3D ??= (async () => {
    try { while (stale3D) { stale3D = false; await draw3D(); } }
    finally { running3D = null; }
  })();
  return running3D;
}

const hidden3D = new Set();   // keys switched off in the 3D viewer
const partOn = new Map();     // `${key}/${part id}` -> shown? (only parts the user switched)
const partShown = (rec, p) => partOn.get(`${rec.key}/${p.id}`) ?? !p.off;
let overlayAlphaFold = false;   // the "Overlay AlphaFold" button, for a single uploaded structure
const overlaysAlphaFold = () => overlayAlphaFold && !compareMode() && !!A?.upload;
let loaded3D = '', loadedKeys = '';   // what the viewer holds, to skip loading the same again
const UPLOAD_COLOR = COMPARE_COLORS[0], ALPHAFOLD_GREY = '#aab2bf';
async function draw3D() {
  viewer ??= await createViewer3D(document.getElementById('viewer3d'), {
    onPick(index, seq, { shift, meta, control }) {
      const at = index < recs.length ? index : 0;   // the overlaid AlphaFold model has the same residues
      const rs = recs.map((rec, i) => (i === at ? rec.residues.find(x => x.seq === seq) : null));
      clickResidue(rs, { shiftKey: shift, metaKey: meta, ctrlKey: control }, { moveCamera: false });
    },
  });
  const now = recs, keys = now.map(rec => rec.key).join();
  const colors = now.map(rec => (compareMode() ? colorOf(rec) : rec.upload ? UPLOAD_COLOR : null));   // null: pLDDT colours
  const models = now.map(rec => rec.model);
  if (overlaysAlphaFold()) { models.push(A.base.model); colors.push(ALPHAFOLD_GREY); }
  const key = keys + colors.join();
  if (key !== loaded3D) {
    const keepView = keys === loadedKeys;   // only the overlay was switched
    loaded3D = loadedKeys = '';
    if (!keepView) toggles.replaceChildren();   // the buttons of what was shown before
    await viewer.load(models, colors.map(c => c && hex(c)), { keepView, comparing: compareMode() });
    loaded3D = key; loadedKeys = keys;
  }
  if (now !== recs) return;   // something else was picked during the load: render3D runs again
  renderToggles();
  paintDomains();
  update3D();
}

// Show/hide buttons under the 3D viewer's title: one per model in a comparison, and for
// uploaded structures one per part (G protein, nanobody, ligands...).
const toggles = document.getElementById('model-toggles');
document.getElementById('look-helices').addEventListener('click', () => viewer?.look());
document.getElementById('look-whole').addEventListener('click', () => viewer?.look({ whole: true }));
function renderToggles() {
  // Each button: { html, title, on, flip() }
  const buttons = [], press = (html, title, on, flip) => buttons.push({ html, title, on, flip });
  if (compareMode()) recs.forEach(rec => {
    const on = !hidden3D.has(rec.key);
    press(`${dot(rec)}${escapeHtml(short(rec))}`, `${on ? 'Hide' : 'Show'} ${short(rec)} in 3D` +
      (rec.upload ? '' : ` (${rec.model.id}, mean pLDDT ${rec.model.mean_plddt.toFixed(1)})`), on,
      () => (on ? hidden3D.add(rec.key) : hidden3D.delete(rec.key)));
  });
  // In a comparison one button covers the same kind of part in every uploaded structure.
  const NAMES = { fusion: 'Fusion proteins', protein: 'Other proteins', ligand: 'Ligands', additive: 'Lipids and ions', water: 'Water' };
  const parts = recs.flatMap(rec => (rec.model.parts || []).filter(p => !compareMode() || p.kind !== 'receptor').map(p => ({ rec, p })));
  const groups = compareMode() ? d3.groups(parts, x => x.p.kind).map(([kind, list]) => ({ name: NAMES[kind], list }))
    : parts.map(x => ({ name: x.p.name, list: [x] }));
  groups.forEach(({ name, list }) => {
    const on = list.some(({ rec, p }) => partShown(rec, p));
    const about = [...new Set(list.map(({ p }) => p.about).filter(Boolean))].join('; ');
    press(escapeHtml(name), `${on ? 'Hide' : 'Show'} in 3D${about ? `: ${about}` : ''}`, on,
      () => list.forEach(({ rec, p }) => partOn.set(`${rec.key}/${p.id}`, !on)));
  });

  toggles.replaceChildren(...buttons.map(({ html, title, on, flip }, i) => {
    const b = document.createElement('button');
    b.innerHTML = html; b.title = title;
    b.setAttribute('aria-pressed', String(on));
    b.addEventListener('click', () => { flip(); renderToggles(); toggles.children[i]?.focus(); update3D(); });
    return b;
  }));
  if (!compareMode() && A.upload) {
    const b = document.createElement('button');
    b.className = 'overlay-alphafold';
    b.textContent = overlayAlphaFold ? 'Remove AlphaFold' : 'Overlay AlphaFold';
    b.title = 'The AlphaFold model of this GPCR in grey, on top of your structure';
    b.addEventListener('click', () => { overlayAlphaFold = !overlayAlphaFold; render3D(); });
    toggles.append(b);
  }
  recs.forEach((rec, i) => {
    const on = !compareMode() || !hidden3D.has(rec.key);
    viewer.setVisible(i, on);
    if (on) rec.model.parts?.forEach(p => { if (!partShown(rec, p)) viewer.setPartVisible(i, p.id, false); });
  });
}

// Where the class template's helix positions come from.
function renderTemplateNote() {
  const el = document.getElementById('template-note');
  const n = template.structures?.length;
  if (template.method === 'experimental') {
    el.textContent = `${A.class} template: helix heights and phases averaged over ${n} inactive-state ` +
      `structures placed in the membrane by OPM (one per receptor).`;
    el.title = template.structures.map(s => `${s.pdb} ${s.receptor}`).join(', ');
  } else {
    el.textContent = `${A.class} template: approximate. There are too few inactive-state structures ` +
      `for an average, so it is measured on one AlphaFold model (${template.reference}).` +
      (template.membrane ? ` The height of the membrane is that of PDB ${template.membrane}, placed by OPM.` : '');
    el.title = '';
  }
  recs.filter(rec => rec.note).forEach(rec => { el.textContent += ` ${gene(rec)}: ${rec.note}`; });
}

// The domains of the parts that are open, or all when colouring by domain.
const domainsInView = () => recs.flatMap(rec => rec.domains.filter(d => view.color === 'domain'
  || opened.parts.has(whereIs(rec, template, d.segments[0][0])?.part.name)));

function renderLegend() {
  const el = document.getElementById('legend');
  const sw = (c, b) => `<span><span class="swatch" style="background:${c};${b ? `border-color:${b}` : ''}"></span>`;
  let entries;
  if (view.color === 'plddt') entries = PLDDT_BANDS.map(b => `${sw(b.color)}${b.label}</span>`);
  else if (view.color === 'hydro') entries = [`<span>Hydrophilic −4.5<span class="gradient" style="background:linear-gradient(90deg,${
    [-4.5, -2.25, 0, 2.25, 4.5].map(hydroScale).join(',')})"></span>+4.5 Hydrophobic (Kyte–Doolittle)</span>`];
  else if (view.color === 'charge') entries = CHARGE_CLASSES.map(c => `${sw(c.color)}${c.label}</span>`);
  else if (view.color === 'type') entries = TYPE_CLASSES.map(c => `${sw(c.color)}${c.label}</span>`);
  else if (view.color === 'domain') entries = [`${sw(NO_DOMAIN.fill, NO_DOMAIN.edge)}${recs.some(rec => rec.domains.length)
    ? 'Not in a folded domain of a loop or end' : `No folded domains known in the loops and ends of ${escapeHtml([...new Set(recs.map(gene))].join(', '))}`}</span>`];
  else if (view.color === 'compare') entries = COMPARE_CLASSES.map(c =>
    `${sw(c.color, c.edge)}${recs.length > 2 ? COMPARE_LABELS_MANY[c.key] : c.label}</span>`);
  else entries = [`${sw('var(--tm)', 'var(--tm-edge)')}TM helix</span>`,
                  `${sw('var(--h8)', 'var(--h8-edge)')}Helix 8</span>`,
                  `${sw('var(--loop)', 'var(--loop-edge)')}Loop / terminus</span>`];
  if (partsOnScreen().some(n => opened.parts.has(n))) entries.push(
    '<span><svg class="key" viewBox="0 0 22 12"><path class="key-helix" d="M1 6Q3.5-3 6 6T11 6T16 6T21 6"/></svg>Helix</span>',
    '<span><svg class="key" viewBox="0 0 22 12"><path class="key-strand" d="M1 4H13V1L21 6L13 11V8H1Z"/></svg>Strand</span>',
    `<span>Loose line = flexible${recs.some(rec => !rec.upload) ? ', or AlphaFold is not confident (pLDDT below 70)' : ''}</span>`);
  const domains = domainsInView();
  entries.push(...new Map(domains.map(d => [d.label, `${sw(d.color)}<b>${escapeHtml(d.label)}</b>&nbsp;${escapeHtml(d.name)}</span>`])).values());
  if (domains.length) entries.push('<span>Shaded block = folded domain, thin line = linker. Borders are estimates from UniProt, TED and AlphaFold’s predicted aligned error</span>');
  const name = rec => escapeHtml(short(rec));
  if (view.mode === 'overlay' && !['compare', 'segment'].includes(view.color)) entries.push(`<span>Bead colours are for ${name(A)}</span>`);
  const gpcrs = d3.groups(recs, rec => rec.entry_name);   // several receptors can be structures of one GPCR
  if (view.mode === 'overlay' && recs.length > 2) {
    entries.push('<span>Letter = the same in all; no letter = they differ or one has no residue here (hover to see each)</span>');
    if (gpcrs.length > 2) entries.push(`<span>Opened loops and ends: ${gpcrs.map(([, rs]) => (rs.length > 1 ? `grey ${escapeHtml(gene(rs[0]))}` : `${dot(rs[0])}${name(rs[0])}`))
      .join(' &nbsp;')}</span>`);
    if (gpcrs.length > 1) entries.push(`<span>Dashed circle = no residue here in ${escapeHtml(gene(A))}</span>`);
  }
  else if (view.mode === 'overlay') entries.push(
    `<span>Split bead = residues differ (<b style="color:${colorOf(A)}">${name(A)}</b> left, ` +
    `<b style="color:${colorOf(recs[1])}">${name(recs[1])}</b> right)${gpcrs.length > 1 ? `; dashed = ${name(recs[1])} only` : ''}</span>`);
  if (recs.some(rec => rec.residues.some(r => r.missing))) entries.push('<span><span class="swatch swatch-missing"></span>Pale, dotted = not resolved in ' +
    `${view.mode === 'overlay' ? 'at least one uploaded structure' : 'the uploaded structure'}</span>`);
  if (recs.some(rec => rec.upload?.differences.length)) entries.push('<span><span class="mutation-key">◆</span> Differs from the human sequence</span>');
  activeMotifs().forEach(m => entries.push(m.bonds ? `<span><svg class="key" viewBox="0 0 22 12"><path class="key-disulfide" d="M1 6H21"/></svg>${bondNames()}</span>`
    : `<span><span class="ring" style="border-color:${m.color}"></span>${m.name} (${m.generic.join(', ')})</span>`));
  if (activeMotifs().some(m => recs.some(rec => rec.residues.some(r => inMotif(m, rec, r) && unlikeMotif(m, r)))))
    entries.push('<span><span class="ring unlike"></span>Dashed ring = not the usual residue of the motif</span>');
  view.custom.forEach(g => entries.push(`${sw(g.color)}${escapeHtml(groupName(g))}</span>`));
  entries.push('<span>Faded = faces the lipids, solid = faces the helix bundle</span>');
  el.innerHTML = entries.join('');
}

// ------------------------------------------------------------------ motifs
// Toggle buttons, one per motif of the receptor's class, and one for disulfide bonds. Several can be on.
const activeMotifs = () => motifsFor(recs).filter(m => view.motifs.has(m.id));
const motifGroup = document.getElementById('motif-group');
function renderMotifButtons() {
  motifGroup.querySelectorAll('button').forEach(b => b.remove());
  const motifs = motifsFor(recs);
  motifGroup.hidden = motifs.length === 0;   // no presets for this class yet
  motifs.forEach(m => {
    const b = document.createElement('button');
    b.dataset.motif = m.id;
    b.style.setProperty('--m', m.color);
    // A dashed ring on the button: a GPCR on screen does not have the whole motif.
    const missing = recs.map(rec => [rec, departures(m, rec)]).filter(([, list]) => list.length);
    b.classList.toggle('unlike', missing.length > 0);
    b.title = m.bonds ? 'Show the disulfide bonds and their cysteines' : [m.generic.join(', '),
      ...missing.map(([rec, list]) => `${compareMode() ? short(rec) : 'Differs'}: ${list.join('; ')}`)].join('\n');
    b.innerHTML = `<span class="ring"></span>${m.name}`;
    b.classList.toggle('on', view.motifs.has(m.id));
    b.setAttribute('aria-pressed', String(view.motifs.has(m.id)));
    motifGroup.appendChild(b);
  });
}
// For the legend: which bonds there are, or how many if that would be a long list.
function bondNames() {
  const names = recs.map(rec => {
    const bonds = rec.disulfides || [];
    return `${compareMode() ? `${escapeHtml(short(rec))} ` : ''}${bonds.length && bonds.length <= 4 ? bonds.map(([a, b]) => `C${a}–C${b}`).join(', ') : bonds.length || 'none'}`;
  });
  return `Disulfide bonds: ${names.join('; ')}`;
}
// The motif residues of every receptor on screen, as 3D targets.
function motifTargets() {
  const motifs = activeMotifs();
  return recs.flatMap((rec, index) => rec.residues
    .filter(r => motifs.some(m => inMotif(m, rec, r)))
    .map(r => ({ index, seq: r.seq })));
}

// ------------------------------------------------------- custom highlights
const escapeHtml = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const hlForm = document.getElementById('highlight-form');
const hlInput = document.getElementById('highlight-input');
const hlColor = document.getElementById('highlight-color');
const hlStatus = document.getElementById('highlight-status');
const hlChips = document.getElementById('highlight-chips');
const PALETTE = ['#e6375a', '#2a9d8f', '#f4a20c', '#7b4fd6', '#1f8bd6', '#7a8a1f'];
let nextId = 1;

// The residue numbers of a group in one receptor.
function residuesOf(g, rec) {
  const find = tokens => resolveSelection(tokens, rec, rec.entry_name === A.entry_name).seqs;
  const removed = find(g.removed);
  return new Set([...find(g.tokens)].filter(seq => !removed.has(seq)));
}
const newGroup = ({ tokens, color, removed = [] }) => ({ id: nextId++, text: tokens.map(t => t.raw).join(', '), color, tokens, removed });
const groupName = g => g.text + (g.removed.length ? ` (${g.removed.length} removed)` : '');
const count = n => `${n} residue${n === 1 ? '' : 's'}`;

const nextColor = () => { hlColor.value = PALETTE[view.custom.length % PALETTE.length]; };   // each group gets a new colour
function addGroup(tokens) {
  view.custom.push(newGroup({ tokens, color: hlColor.value }));
  nextColor();
  customChanged();
}
// Take this residue ([one per receptor]) out of every highlight group. Returns whether it was in one.
function unhighlight(rs) {
  const inGroup = g => rs.some((r, i) => r && residuesOf(g, recs[i]).has(r.seq));
  const hits = view.custom.filter(inGroup);
  if (!hits.length) return false;
  const tokens = new Map(rs.flatMap((r, i) => (r ? [tokenOf(r, recs[i])] : [])).map(t => [`${t.entry} ${t.raw}`, t]));
  hits.forEach(g => g.removed.push(...tokens.values()));
  view.custom = view.custom.filter(g => !hits.includes(g) || recs.some(rec => residuesOf(g, rec).size));   // drop empty groups
  customChanged();
  return true;
}
const tokenOf = (r, rec) => tokenFor(r, rec, `${compareMode() ? `${gene(rec)} ` : ''}${r.aa}${r.seq}`);

// The groups as residue sets for each receptor on screen.
function resolvedCustom() {
  if (!A) return [];
  return view.custom.map(g => {
    const seqs = new Map(recs.map(rec => [rec.key, residuesOf(g, rec)]));
    return { color: g.color, seqs };
  });
}

function renderChips() {
  hlChips.innerHTML = '';
  view.custom.forEach(g => {
    const n = residuesOf(g, A).size || d3.max(recs, rec => residuesOf(g, rec).size);
    const chip = document.createElement('span');
    chip.className = 'chip';
    chip.innerHTML = `<span class="swatch" style="background:${g.color}"></span><span></span>` +
      `<span class="muted"></span><button type="button" aria-label="Remove">×</button>`;
    chip.children[1].textContent = groupName(g);
    chip.children[2].textContent = count(n);
    chip.querySelector('button').addEventListener('click', () => {
      view.custom = view.custom.filter(x => x.id !== g.id);
      customChanged();
    });
    hlChips.appendChild(chip);
  });
}

function customChanged() {
  const groups = resolvedCustom();
  plots.forEach(p => p.set('custom', groups));
  renderChips(); renderLegend();
  update3D();
  updateAddress();
}

hlForm.addEventListener('submit', e => {
  e.preventDefault();
  const text = hlInput.value.trim();
  if (!text) { addSelected(); return; }
  const tokens = parseSelection(text);
  const bad = tokens.filter(t => t.kind === 'bad').map(t => t.raw);
  const good = tokens.filter(t => t.kind !== 'bad');
  if (!good.length) { hlStatus.textContent = `Not understood: ${bad.join(', ')}`; return; }
  const { seqs, missing, differ } = resolveSelection(good, A, true);
  const notes = [];
  if (bad.length) notes.push(`not understood: ${bad.join(', ')}`);
  if (missing.length) notes.push(`not in ${short(A)}: ${missing.join(', ')}`);
  if (differ.length) notes.push(`in ${short(A)}, ${differ.join(', ')}`);
  hlStatus.textContent = `${count(seqs.size)} highlighted` + (notes.length ? ` (${notes.join('; ')})` : '');
  hlInput.value = '';
  addGroup(good);
  const group = resolvedCustom().at(-1);
  reveal(recs.flatMap(rec => [...group.seqs.get(rec.key)].map(seq => ({ rec, seq }))));
});
// Add with an empty box: the residues selected by clicking become a highlight.
function addSelected() {
  if (!selection.length) { hlStatus.textContent = 'Click a residue in the plot first, or type one here'; return; }
  const tokens = new Map(selection.flatMap(rs => {
    const own = rs.map((r, i) => (r ? tokenOf(r, recs[i]) : null)).filter(Boolean);
    return own.map(t => [`${t.entry} ${t.raw}`, t]);   // counterparts share a generic number: one token
  }));
  hlStatus.textContent = `${count(selection.length)} highlighted`;
  addGroup([...tokens.values()]);
  select([]);   // so that the new colour shows, and the next click starts afresh
}
// Clear all: highlights, the selection and the motifs, in the plot and in 3D.
document.getElementById('highlight-clear').addEventListener('click', () => {
  view.custom = []; hlStatus.textContent = '';
  view.motifs.clear();
  renderMotifButtons();
  plots.forEach(p => p.set('motifs', []));
  selection = [];
  lit.clear();
  plots.forEach(p => p.set('lit', lit));
  paintDomains();
  customChanged();
  select([]);
});
// The "?" at the end of the toolbar.
const helpButton = document.getElementById('help-button'), help = document.getElementById('help');
function showHelp(on) { help.hidden = !on; helpButton.setAttribute('aria-expanded', String(on)); }
helpButton.addEventListener('click', () => showHelp(help.hidden));
document.addEventListener('pointerdown', e => { if (!help.contains(e.target) && !helpButton.contains(e.target)) showHelp(false); });
document.addEventListener('keydown', e => { if (e.key === 'Escape' && !help.hidden) { showHelp(false); helpButton.focus(); } });
// Shift-click would otherwise also select the text of the page up to there.
document.getElementById('plots').addEventListener('mousedown', e => { if (e.shiftKey) e.preventDefault(); });

// ------------------------------------------------------------------ export
const COLOR_NAMES = { segment: 'segment', plddt: 'pLDDT', compare: 'compare', hydro: 'hydrophobicity (Kyte–Doolittle)', charge: 'charge', type: 'residue type', domain: 'folded domain' };
function exportName(ext) {
  const parts = [recs.map(short).join('_vs_'), ...(view.mode === 'overlay' ? ['overlay'] : [])];
  return `${parts.join('_')}_snakeplot.${ext}`.replace(/[^\w.+-]+/g, '_');
}
function currentSvg() {
  const els = [...document.querySelectorAll('#plots svg')];
  const title = !compareMode() ? full(A)
    : view.mode === 'overlay' ? `${recs.map(short).join(', ')} overlaid` : `${recs.map(short).join(', ')} compared`;
  // One caption per plot, each a list of names in their colours.
  const names = recs.map(rec => ({ text: full(rec), color: colorOf(rec) }));
  const captions = view.mode === 'overlay' ? [names] : view.mode === 'side' ? names.map(n => [n]) : [];
  const subtitle = [A.class, `colour: ${COLOR_NAMES[view.color]}`,
    ...view.custom.map(g => `highlight ${groupName(g)}`),
    ...activeMotifs().map(m => `motif ${m.name}`)].join(' · ');
  const credit = ['Generic numbers and segments: GPCRdb', recs.some(rec => !rec.upload) && 'Structure and pLDDT: AlphaFold DB (CC BY 4.0)',
    domainsInView().length && 'Domain borders: UniProt, TED, AlphaFold PAE (estimates)',
    recs.some(rec => rec.upload) && 'Pale = not resolved in the uploaded structure, ◆ = differs from the human sequence'].filter(Boolean).join('. ') + '.';
  return buildSvg(els, { title, subtitle, captions, credit });
}
async function runExport(btn, job) {
  const label = btn.textContent;
  btn.disabled = true; btn.textContent = '…';
  hlStatus.textContent = '';
  // Say what went wrong next to the Highlight box, where it is seen.
  const failed = why => { btn.textContent = '!'; hlStatus.textContent = why; };
  try {
    const result = await job();
    if (result === 'saved' || result === 'declined') btn.textContent = result === 'saved' ? '✓' : label;
    else failed(String(result));
  } catch (e) { failed(`Export failed: ${e.message}`); }
  setTimeout(() => { btn.textContent = label; btn.disabled = false; }, 1200);
}
document.getElementById('export-svg').addEventListener('click', e =>
  runExport(e.currentTarget, () => saveFile(exportName('svg'), currentSvg().text)));
document.getElementById('export-png').addEventListener('click', e =>
  runExport(e.currentTarget, async () => saveFile(exportName('png'), await svgToPng(currentSvg(), 3))));
document.getElementById('export-list').addEventListener('click', e => runExport(e.currentTarget, () => {
  // One row per residue: each highlight group and each active motif, for every receptor on screen.
  const rows = [['group', 'colour', 'receptor', 'residue', 'number', 'generic_number', 'segment', 'domain', 'plddt', 'note']];
  const add = (group, color, rec, set, note = () => '') => rec.residues.filter(r => set(r)).forEach(r =>
    rows.push([group, color, short(rec), `${r.aa}${r.seq}`, r.seq, r.display || '', r.segment, r.domain?.label || '', r.plddt ?? '',
      [r.missing && 'not resolved', r.mutation, note(r)].filter(Boolean).join('; ')]));
  view.custom.forEach(g => recs.forEach(rec => {
    const seqs = residuesOf(g, rec);
    add(g.text, g.color, rec, r => seqs.has(r.seq));
  }));
  activeMotifs().forEach(m => recs.forEach(rec => add(m.name, m.color, rec, r => inMotif(m, rec, r), r => unlikeMotif(m, r) && `usually ${unlikeMotif(m, r)}`)));
  if (rows.length === 1) return 'Nothing to list yet: add a highlight or turn on a motif first';
  return saveFile(exportName('csv').replace('_snakeplot', '_selection'), `\uFEFF${toCsv(rows)}`);   // the mark at the start makes Excel read ⁺ and β correctly
}));
motifGroup.addEventListener('click', e => {
  const btn = e.target.closest('button');
  if (!btn) return;
  const id = btn.dataset.motif;
  view.motifs.has(id) ? view.motifs.delete(id) : view.motifs.add(id);
  btn.classList.toggle('on', view.motifs.has(id));
  btn.setAttribute('aria-pressed', String(view.motifs.has(id)));
  plots.forEach(p => p.set('motifs', activeMotifs()));
  activeMotifs().filter(m => m.id === id).forEach(revealMotif);
  renderLegend();
  update3D();
  updateAddress();
});

// ------------------------------------------------------------------ routing
// The address has two parts: what is showing, and after "?" the highlights and motifs that are on.
// The page keeps the second part up to date itself, without adding steps for the back button.
const addressBase = () => location.hash.slice(1).split('?')[0];
function updateAddress(base = addressBase()) {
  const state = writeState(view.custom, view.motifs);
  if (state && !base) base = recs.map(rec => rec.key).join('+');   // the opening page has no address of its own
  const hash = base ? `#${base}${state ? `?${state}` : ''}` : '';
  if (hash !== location.hash || !history.state?.seen) history.replaceState({ seen: true }, '', hash || location.pathname + location.search);
}
// Take the highlights and motifs from an address that was typed, pasted or refreshed. Going to another
// tab, or back, keeps those that are on. Returns whether there were any.
let firstRoute = true;
function readAddress(keys) {
  const fresh = firstRoute || !history.state?.seen, text = location.hash.split('?').slice(1).join('?');
  firstRoute = false;
  if (!fresh || !text) return false;
  const { groups, motifs } = readState(text, { several: keys.length > 1, geneOf: entry => byEntry.get(entry)?.gene || null });
  view.custom = groups.map(newGroup);
  view.motifs = motifs;
  nextColor();
  return true;
}
// A link to what is already showing does nothing, though the address may have highlights that the link lacks.
document.addEventListener('click', e => {
  const href = e.target.closest?.('a[href^="#"]')?.getAttribute('href');
  if (href && href.slice(1) === addressBase() && !e.metaKey && !e.ctrlKey && !e.shiftKey) e.preventDefault();
});

const tabs = createTabs(document.getElementById('tabs'), byEntry, uploads, { onChange: updateModeButtons });
const uploadDialog = createUploadDialog({ rows: index, loadReceptor, loadSequences, loadCas,
  async onAdd(files, remember) {
    const keys = [];
    for (const f of files) keys.push(await uploads.add(f));
    if (remember) {
      const saved = await Promise.all(keys.map(k => uploads.remember(fileOf(k), true)));
      if (saved.includes(false)) notice('This browser does not allow saving files here, so your structures last until the page closes.');
    }
    keys.slice(1).forEach(tabs.openQuietly);   // the others get a tab too
    location.hash = keys[0];
  } });
document.getElementById('upload-button').addEventListener('click', () => uploadDialog.open());
const structureMenu = createStructureMenu(document.getElementById('structure-menu'), { uploads, tabs,
  nameOf: entry => byEntry.get(entry).gene || entry, onUpload: () => uploadDialog.open(), onDelete: key => tabs.forget(key) });

// One line under the tabs, for things that did not go as expected.
function notice(text) {
  const el = document.getElementById('notice');
  el.hidden = !text;
  el.querySelector('span').textContent = text || '';
}
document.querySelector('#notice button').addEventListener('click', () => notice(''));

// Show these receptors (keys of one class): one page, or a comparison.
let routeRequest = 0;
async function show(keys, restored = false) {
  const request = ++routeRequest;
  const [tpl, ...loaded] = await Promise.all([loadTemplate(byEntry.get(entryOf(keys[0])).class), ...keys.map(loadRecord)]);
  if (request !== routeRequest) return;   // another tab was clicked meanwhile
  const was = compareMode();
  recs = loaded; A = recs[0]; template = tpl;
  view.mode = !compareMode() ? 'single' : recs.length > 2 ? 'overlay' : view.compareAs;
  // Compare colouring only makes sense in a comparison; switch it on/off with it.
  if (compareMode() && !was) view.color = 'compare';
  if (!compareMode() && view.color === 'compare') view.color = 'segment';
  updatePlddtButton();
  setOn(document.querySelector('.group[data-control="color"]'), view.color);
  hlStatus.textContent = '';   // it was about the GPCR shown before
  tabs.show(keys);
  const fromList = document.documentElement.dataset.view !== 'receptor';
  document.documentElement.dataset.view = 'receptor';
  if (fromList) scrollTo(0, 0);
  tip.hidden = true;
  renderMotifButtons();
  await renderPlots();
  if (request !== routeRequest) return;
  renderChips();
  if (restored) {   // open the boxes that hide something, as when it was added
    activeMotifs().forEach(revealMotif);
    resolvedCustom().forEach(g => reveal(recs.flatMap(rec => [...g.seqs.get(rec.key)].map(seq => ({ rec, seq })))));
  }
  await render3D();
}

function showIndex() {
  routeRequest++;   // drop a receptor that is still loading
  tabs.show([]);
  document.documentElement.dataset.view = 'index';
  document.title = 'GPCR3D';
  tip.hidden = true;
  scrollTo(0, 0);
  document.getElementById('search').focus();
}

let routeNotice = false;   // is the notice on screen about the address?
const tell = text => { notice(text); routeNotice = true; };
async function route() {
  const hash = addressBase().toLowerCase();
  if (routeNotice) { notice(''); routeNotice = false; }   // it was about the page before this one
  if (hash === 'all') { readAddress([]); updateAddress(); return showIndex(); }
  // Names that do not exist, repeats and other classes are dropped.
  // An uploaded structure that is no longer here is replaced by the AlphaFold model.
  const asked = hash.split('+').filter(Boolean), wanted = asked.filter(k => byEntry.has(entryOf(k)));
  const names = [...new Set(wanted.map(k => (tabs.exists(k) ? k : entryOf(k))))];
  if (wanted.some(k => !tabs.exists(k))) {
    tell('An uploaded structure is no longer open. Uploads are forgotten when the page is closed or refreshed, unless "Remember" is ticked.');
  }
  const classOf = k => byEntry.get(entryOf(k)).class;
  const keys = names.filter(k => classOf(k) === classOf(names[0])).slice(0, MAX_COMPARE);
  const unknown = asked.filter(k => !wanted.includes(k)).map(entryOf), left = names.filter(k => !keys.includes(k)).map(k => byEntry.get(entryOf(k)).gene);
  if (unknown.length) tell(`There is no GPCR called ${unknown.join(' or ')} here. Use "+ Add GPCR" to find one.`);
  else if (left.length) tell(`${left.join(', ')} left out: only up to ${MAX_COMPARE} GPCRs of the same class can be compared.`);
  // The address then says what is really shown.
  const showing = keys.length ? keys : [tabs.firstKey];
  const restored = readAddress(showing);
  updateAddress(hash && routeNotice ? showing.join('+') : undefined);
  try { await show(showing, restored); }
  catch (e) {
    console.error(e);
    notice(e instanceof FileProblem ? `This structure cannot be shown. ${e.message}` : 'Something went wrong while loading this page. Refresh to try again.');
  }
}
addEventListener('hashchange', route);

// Toolbar buttons
function setOn(group, value) {
  group.querySelectorAll('button').forEach(b => b.classList.toggle('on', b.dataset.value === value));
}
// pLDDT is AlphaFold's confidence, so an uploaded structure has none.
function updatePlddtButton() {
  const none = view.mode === 'overlay' ? !!A.upload : recs.every(rec => rec.upload);
  const b = document.querySelector('[data-control="color"] [data-value="plddt"]');
  b.disabled = none;
  b.title = none ? 'Only AlphaFold models have pLDDT values' : '';
  if (none && view.color === 'plddt') { view.color = 'segment'; setOn(b.parentElement, view.color); }
}
// Side by side is only offered for two receptors; three or four are overlaid.
function updateModeButtons() {
  const group = document.querySelector('.group[data-control="mode"]');
  setOn(group, view.mode);
  const side = group.querySelector('[data-value="side"]');
  side.disabled = tabs.base.length > 2;
  side.title = side.disabled ? 'Side by side works with two GPCRs. Three or four are overlaid.' : '';
}
// Single, side by side or overlay. The first and the others are different
// addresses, so switching between them goes through route() like a tab click.
async function setMode(value) {
  if (value === 'single') { location.hash = A.key; return; }
  view.compareAs = value;
  if (!compareMode()) {
    const group = tabs.base;   // the remembered comparison, or just this receptor
    location.hash = (group.length > 1 ? group : [A.key, defaultPartner()]).join('+');
    return;
  }
  view.mode = value;
  updateModeButtons();
  updatePlddtButton();
  await renderPlots();
  await render3D();
}
// Who to compare with when nothing is ticked: for an uploaded structure its AlphaFold
// model, otherwise another open tab of the class, else the next receptor in the family, else any of the class.
function defaultPartner() {
  if (A.upload) return A.entry_name;
  const meta = byEntry.get(A.entry_name);
  const others = index.filter(r => r.class === meta.class && r.entry !== A.entry_name);
  return (others.find(r => tabs.open.includes(r.entry)) || others.find(r => r.family === meta.family) || others[0]).entry;
}
document.querySelectorAll('.toolbar .group[data-control]').forEach(group => {
  group.addEventListener('click', async e => {
    const btn = e.target.closest('button');
    if (!btn) return;
    const control = group.dataset.control, value = btn.dataset.value;
    if (view[control] === value) return;
    if (control === 'mode') await setMode(value);
    else {
      view[control] = value;
      setOn(group, value);
      plots.forEach(p => p.set(control, value));
      if (control === 'color') { renderLegend(); paintDomains(); }
    }
  });
});

renderIndex(index, {
  list: document.getElementById('index-list'),
  search: document.getElementById('search'),
  summary: document.getElementById('index-summary'),
});
await route();
