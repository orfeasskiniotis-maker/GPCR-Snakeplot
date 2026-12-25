// Page entry point.
//
// Tabs along the top hold the open receptors (tabs.js). The address hash says
// what is showing below them:
//   (no hash)       the first tab, so the site opens on a receptor
//   #adrb2_human    one receptor page: snake plot + 3D viewer
//   #adrb2_human+drd2_human   a comparison of 2 to 4 receptors of one class
//   #all            every receptor, searchable; picking one opens it in a tab
//
// A comparison is drawn in one of two ways:
//   side     one plot each, next to each other (two receptors)
//   overlay  two to four receptors drawn into the same template slots in one plot
// In both, the 3D viewer shows the models superposed, one colour per receptor.
import { createSnakePlot, bounds } from './snakeplot.js';
import { createViewer3D } from './viewer3d.js';
import { layoutReceptor } from './layout.js';
import { PLDDT_BANDS, COMPARE_CLASSES, COMPARE_LABELS_MANY, CHARGE_CLASSES, TYPE_CLASSES, hydroScale } from './colors.js';
import { parseSelection, resolveSelection } from './selection.js';
import { buildSvg, svgToPng, toCsv, saveFile } from './export.js';
import { motifsForClass } from './motifs.js';
import { renderIndex } from './index-page.js';
import { createTabs, MAX_COMPARE } from './tabs.js';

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
  templates[cls] ??= await getJSON(`data/templates/class${cls}.json`);
  return templates[cls];
}
const short = rec => rec.gene || rec.entry_name;

// --------------------------------------------------------------- state
const view = { mode: 'single', color: 'segment', label: 'aa', motifs: new Set(), custom: [] };   // toolbar choices
// view.custom: the user's highlight groups, [{id, text, color, tokens}]. They
// are kept as typed and resolved again for each receptor shown.
// view.mode follows from what is open: 'single' for one receptor, view.compareAs
// for two, and always 'overlay' for three or four.
view.compareAs = 'side';
let recs = [];               // the receptors on screen: one, or the comparison
let A = null;                // recs[0]
let template = null, frame = null;
let plots = [], viewer = null;   // plots: one per receptor, or a single one in overlay

// Residue of `rec` with the same generic number as residue r (or null).
const counterpart = (r, rec) => (r && r.generic && rec ? rec.residues.find(x => x.generic === r.generic) || null : null);
const compareMode = () => recs.length > 1;
const colorOf = rec => tabs.colorOf(rec.entry_name);

// The plot frame: the reference receptor's box, grown to fit those on screen. Using
// the same frame for every receptor keeps residues with the same generic
// number on the same spot on screen when you move between receptors.
async function computeFrame() {
  const ref = await loadReceptor(template.reference);
  return [ref, ...recs].map(rec => bounds(layoutReceptor(rec, template, new Set()), template.membrane_half_px))
    .reduce((a, b) => ({ x0: Math.min(a.x0, b.x0), x1: Math.max(a.x1, b.x1),
                         y0: Math.min(a.y0, b.y0), y1: Math.max(a.y1, b.y1) }));
}

// ---------------------------------------------------------------- tooltip
const tip = document.getElementById('tooltip');
function tipRow(r, rec, color) {
  const dot = color ? `<span class="dot" style="background:${color}"></span>` : '';
  if (!r) return `<div class="row">${dot}<span class="muted">${short(rec)}: no residue here</span></div>`;
  return `<div class="row">${dot}<b>${r.aa}${r.seq}</b> <span class="muted">${r.display || 'no generic number'}</span></div>
    <div class="muted">${compareMode() ? short(rec) + ' · ' : ''}${r.segment} · pLDDT ${r.plddt ?? '–'}</div>`;
}
// rs: one residue (or null) per receptor on screen, in the order of recs.
function showTip(rs, event) {
  if (!rs?.some(Boolean)) { tip.hidden = true; return; }
  tip.innerHTML = rs.map((r, i) => tipRow(r, recs[i], compareMode() ? colorOf(recs[i]) : null)).join('');
  tip.hidden = false;
  const pad = 14;
  let x = event.clientX + pad, y = event.clientY + pad;
  const box = tip.getBoundingClientRect();
  if (x + box.width > innerWidth - 8) x = event.clientX - box.width - pad;
  if (y + box.height > innerHeight - 8) y = event.clientY - box.height - pad;
  tip.style.left = `${x}px`; tip.style.top = `${y}px`;
}

// -------------------------------------------------------------- selection
const selectionLabel = document.getElementById('selection-label');

// Fill the gaps: the residue with the same generic number in the other receptors.
function withCounterparts(rs) {
  const first = rs.find(Boolean);
  return recs.map((rec, i) => rs[i] || counterpart(first, rec));
}
const targets3D = rs => rs.map((r, index) => ({ index, seq: r?.seq }));

// Select these residues everywhere: plots, 3D, label.
function select(rs, { focus3d = true } = {}) {
  rs = withCounterparts(rs);
  const first = rs.find(Boolean);
  if (!first) return;
  const fmt = r => (r ? `${r.aa}${r.seq}` : '–');
  selectionLabel.textContent = [...rs.map((r, i) => (compareMode() ? `${short(recs[i])} ${fmt(r)}` : fmt(r))),
    first.display || first.segment].join(' · ');
  if (view.mode === 'overlay') plots[0].select(rs.map(r => r?.seq));
  else plots.forEach((p, i) => p.select([rs[i]?.seq]));
  if (focus3d) viewer?.focus(targets3D(rs));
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
    link(`https://alphafold.ebi.ac.uk/entry/${rec.accession}`, `AlphaFold ${rec.model.id}`)].join(' · ');
  if (compareMode()) {
    const names = recs.map(short).join(', ');
    document.title = `${names} · GPCR Snake Plot`;
    el('receptor-name').textContent = names;
    el('receptor-gene').textContent = 'compared';
    el('crumb-path').textContent = A.class;
    el('receptor-meta').innerHTML = recs.map(rec => `<span class="meta-row">${dot(rec)}${rec.name}: ${links(rec)}</span>`).join('');
    el('model-label').textContent = `AlphaFold models, superposed on ${short(byEntry.get(template.reference) || { entry_name: template.reference })} TM C-alphas`;
  } else {
    document.title = `${A.name} · GPCR Snake Plot`;
    el('receptor-name').textContent = A.name;
    el('receptor-gene').textContent = A.gene;
    const meta = byEntry.get(A.entry_name);
    el('crumb-path').textContent = meta ? `${meta.ligand_type} › ${meta.family}` : '';
    el('receptor-meta').innerHTML = `${A.class} · ${links(A)}`;
    el('model-label').textContent = `AlphaFold model ${A.model.id} v${A.model.version} · mean pLDDT ${A.model.mean_plddt.toFixed(1)}`;
  }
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
  const shared = { frame, color: view.color, label: view.label, motifs: activeMotifs(), custom: resolvedCustom() };
  const caption = rec => `${dot(rec)}${rec.name} (${short(rec)})`;
  if (view.mode === 'overlay') {
    const [svg] = makeFigures([recs.map(caption).join(' &nbsp; ')]);
    svg.setAttribute('aria-label', `Snake plots of ${recs.map(short).join(', ')}, overlaid`);
    plots = [createSnakePlot(svg, A, template, { ...shared, partners: recs.slice(1), overlay: true, colors: recs.map(colorOf),
      onHover: hover, onClick: rs => select(rs) })];
  } else {
    const svgs = makeFigures(recs.map(caption));
    plots = recs.map((rec, i) => {
      svgs[i].setAttribute('aria-label', `Snake plot of ${short(rec)}`);
      const only = ([r]) => recs.map((_, k) => (k === i ? r : null));   // this receptor's residue, in its place
      return createSnakePlot(svgs[i], rec, template, { ...shared, partners: recs.filter(x => x !== rec),
        onHover: (rs, event) => hover(rs && only(rs), event),
        onClick: rs => select(only(rs)) });
    });
  }
  selectionLabel.textContent = '';
  renderTemplateNote();
  renderHeader();
  renderLegend();
  alignViewer();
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

const hidden3D = new Set();   // entry names switched off in the 3D viewer
let loaded3D = '';            // what the viewer holds, to skip loading the same again
async function draw3D() {
  viewer ??= await createViewer3D(document.getElementById('viewer3d'), {
    onPick(index, seq) {
      const rs = recs.map((rec, i) => (i === index ? rec.residues.find(x => x.seq === seq) : null));
      if (rs.some(Boolean)) select(rs, { focus3d: false });
    },
  });
  const now = recs, colors = compareMode() ? now.map(colorOf) : null;
  const key = now.map((rec, i) => rec.entry_name + (colors ? colors[i] : '')).join();
  if (key !== loaded3D) {
    loaded3D = '';
    await viewer.load(now.map(rec => rec.model), colors?.map(hex));
    loaded3D = key;
  }
  if (now !== recs) return;   // something else was picked during the load: render3D runs again
  renderToggles();
  viewer.mark(motifTargets());
}

// Show/hide buttons for the superposed models. Only in a comparison.
const toggles = document.getElementById('model-toggles');
function renderToggles() {
  toggles.replaceChildren(...(compareMode() ? recs : []).map((rec, i) => {
    const on = !hidden3D.has(rec.entry_name), b = document.createElement('button');
    b.innerHTML = `${dot(rec)}${escapeHtml(short(rec))}`;
    b.title = `${on ? 'Hide' : 'Show'} ${short(rec)} in 3D (${rec.model.id}, mean pLDDT ${rec.model.mean_plddt.toFixed(1)})`;
    b.setAttribute('aria-pressed', String(on));
    b.addEventListener('click', () => {
      on ? hidden3D.add(rec.entry_name) : hidden3D.delete(rec.entry_name);
      renderToggles();
      toggles.children[i]?.focus();
      viewer.mark(motifTargets());
    });
    viewer.setVisible(i, on);
    return b;
  }));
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
      `for an average, so it is measured on one AlphaFold model (${template.reference}).`;
    el.title = '';
  }
}

function renderLegend() {
  const el = document.getElementById('legend');
  const sw = (c, b) => `<span><span class="swatch" style="background:${c};${b ? `border-color:${b}` : ''}"></span>`;
  let entries;
  if (view.color === 'plddt') entries = PLDDT_BANDS.map(b => `${sw(b.color)}${b.label}</span>`);
  else if (view.color === 'hydro') entries = [`<span>Hydrophilic −4.5<span class="gradient" style="background:linear-gradient(90deg,${
    [-4.5, -2.25, 0, 2.25, 4.5].map(hydroScale).join(',')})"></span>+4.5 Hydrophobic (Kyte–Doolittle)</span>`];
  else if (view.color === 'charge') entries = CHARGE_CLASSES.map(c => `${sw(c.color)}${c.label}</span>`);
  else if (view.color === 'type') entries = TYPE_CLASSES.map(c => `${sw(c.color)}${c.label}</span>`);
  else if (view.color === 'compare') entries = COMPARE_CLASSES.map(c =>
    `${sw(c.color, c.edge)}${recs.length > 2 ? COMPARE_LABELS_MANY[c.key] : c.label}</span>`);
  else entries = [`${sw('var(--tm)', 'var(--tm-edge)')}TM helix</span>`,
                  `${sw('var(--h8)', 'var(--h8-edge)')}Helix 8</span>`,
                  `${sw('var(--loop)', 'var(--loop-edge)')}Loop / terminus</span>`];
  if (view.mode === 'overlay' && !['compare', 'segment'].includes(view.color)) entries.push(`<span>Bead colours are for ${short(A)}</span>`);
  if (view.mode === 'overlay' && recs.length > 2) entries.push(
    '<span>Letter = the same in all; no letter = they differ or one has no residue here (hover to see each)</span>',
    `<span>Loops and ends: ${recs.map(rec => `${dot(rec)}${short(rec)}`).join(' &nbsp;')}. Filled dot = more residues, click to show</span>`,
    `<span>Dashed circle = no residue here in ${short(A)}</span>`);
  else if (view.mode === 'overlay') entries.push(
    `<span>Split bead = residues differ (<b style="color:${colorOf(A)}">${short(A)}</b> left, ` +
    `<b style="color:${colorOf(recs[1])}">${short(recs[1])}</b> right); dashed = ${short(recs[1])} only</span>`);
  activeMotifs().forEach(m => entries.push(
    `<span><span class="ring" style="border-color:${m.color}"></span>${m.name} (${m.generic.join(', ')})</span>`));
  view.custom.forEach(g => entries.push(`<span>${sw(g.color)}${escapeHtml(g.text)}</span>`));
  entries.push('<span>Faded = faces the lipids, solid = faces the helix bundle</span>');
  el.innerHTML = entries.join('');
}

// ------------------------------------------------------------------ motifs
// Toggle buttons, one per motif of the receptor's class. Several can be on.
const activeMotifs = () => motifsForClass(A?.class_template).filter(m => view.motifs.has(m.id));
const motifGroup = document.getElementById('motif-group');
function renderMotifButtons() {
  motifGroup.querySelectorAll('button').forEach(b => b.remove());
  const motifs = motifsForClass(A.class_template);
  motifGroup.hidden = motifs.length === 0;   // no presets for this class yet
  motifs.forEach(m => {
    const b = document.createElement('button');
    b.dataset.motif = m.id;
    b.style.setProperty('--m', m.color);
    b.title = m.generic.join(', ');
    b.innerHTML = `<span class="ring"></span>${m.name}`;
    b.classList.toggle('on', view.motifs.has(m.id));
    b.setAttribute('aria-pressed', String(view.motifs.has(m.id)));
    motifGroup.appendChild(b);
  });
}
// The motif residues of every receptor on screen, as 3D targets.
// (Also the residues of the user's highlight groups.)
function motifTargets() {
  const generics = new Set(activeMotifs().flatMap(m => m.generic));
  const custom = resolvedCustom();
  return recs.flatMap((rec, index) => rec.residues
    .filter(r => generics.has(r.generic) || custom.some(g => g.seqs.get(rec.entry_name)?.has(r.seq)))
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

// The groups as residue sets for each receptor on screen.
function resolvedCustom() {
  if (!A) return [];
  return view.custom.map(g => {
    const seqs = new Map(recs.map((rec, i) => [rec.entry_name, resolveSelection(g.tokens, rec, i === 0).seqs]));
    return { color: g.color, seqs };
  });
}

function renderChips() {
  hlChips.innerHTML = '';
  view.custom.forEach(g => {
    const n = resolveSelection(g.tokens, A, true).seqs.size;
    const chip = document.createElement('span');
    chip.className = 'chip';
    chip.innerHTML = `<span class="swatch" style="background:${g.color}"></span><span></span>` +
      `<span class="muted"></span><button type="button" aria-label="Remove">×</button>`;
    chip.children[1].textContent = g.text;
    chip.children[2].textContent = `${n} residue${n === 1 ? '' : 's'}`;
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
  viewer?.mark(motifTargets());
}

hlForm.addEventListener('submit', e => {
  e.preventDefault();
  const text = hlInput.value.trim();
  if (!text) return;
  const tokens = parseSelection(text);
  const bad = tokens.filter(t => t.kind === 'bad').map(t => t.raw);
  const good = tokens.filter(t => t.kind !== 'bad');
  if (!good.length) { hlStatus.textContent = `Not understood: ${bad.join(', ')}`; return; }
  const { seqs, missing } = resolveSelection(good, A, true);
  view.custom.push({ id: nextId++, text: good.map(t => t.raw).join(', '), color: hlColor.value, tokens: good });
  const notes = [];
  if (bad.length) notes.push(`not understood: ${bad.join(', ')}`);
  if (missing.length) notes.push(`not in ${short(A)}: ${missing.join(', ')}`);
  hlStatus.textContent = `${seqs.size} residue${seqs.size === 1 ? '' : 's'} highlighted` + (notes.length ? ` (${notes.join('; ')})` : '');
  hlInput.value = '';
  hlColor.value = PALETTE[view.custom.length % PALETTE.length];   // next group gets a new colour
  customChanged();
});
document.getElementById('highlight-clear').addEventListener('click', () => {
  view.custom = []; hlStatus.textContent = '';
  customChanged();
});

// ------------------------------------------------------------------ export
const COLOR_NAMES = { segment: 'segment', plddt: 'pLDDT', compare: 'compare', hydro: 'hydrophobicity (Kyte–Doolittle)', charge: 'charge', type: 'residue type' };
function exportName(ext) {
  const parts = [recs.map(short).join('_vs_'), ...(view.mode === 'overlay' ? ['overlay'] : [])];
  return `${parts.join('_')}_snakeplot.${ext}`.replace(/[^\w.+-]+/g, '_');
}
function currentSvg() {
  const els = [...document.querySelectorAll('#plots svg')];
  const full = rec => `${rec.name} (${short(rec)})`;
  const title = !compareMode() ? full(A)
    : view.mode === 'overlay' ? `${recs.map(short).join(', ')} overlaid` : `${recs.map(short).join(', ')} compared`;
  // One caption per plot, each a list of names in their colours.
  const names = recs.map(rec => ({ text: full(rec), color: colorOf(rec) }));
  const captions = view.mode === 'overlay' ? [names] : view.mode === 'side' ? names.map(n => [n]) : [];
  const subtitle = [A.class, `colour: ${COLOR_NAMES[view.color]}`,
    ...view.custom.map(g => `highlight ${g.text}`),
    ...activeMotifs().map(m => `motif ${m.name}`)].join(' · ');
  return buildSvg(els, { title, subtitle, captions });
}
async function runExport(btn, job) {
  const label = btn.textContent;
  btn.disabled = true; btn.textContent = '…';
  try {
    const result = await job();
    btn.textContent = result === 'saved' ? '✓' : result === 'declined' ? label : '!';
    if (result !== 'saved' && result !== 'declined') btn.title = String(result);
  } catch (e) { btn.textContent = '!'; btn.title = e.message; }
  setTimeout(() => { btn.textContent = label; btn.disabled = false; }, 1200);
}
document.getElementById('export-svg').addEventListener('click', e =>
  runExport(e.currentTarget, () => saveFile(exportName('svg'), currentSvg().text)));
document.getElementById('export-png').addEventListener('click', e =>
  runExport(e.currentTarget, async () => saveFile(exportName('png'), await svgToPng(currentSvg(), 3))));
document.getElementById('export-list').addEventListener('click', e => runExport(e.currentTarget, () => {
  // One row per residue: each highlight group and each active motif, for every receptor on screen.
  const rows = [['group', 'colour', 'receptor', 'residue', 'number', 'generic_number', 'segment', 'plddt']];
  const add = (group, color, rec, set) => rec.residues.filter(r => set(r)).forEach(r =>
    rows.push([group, color, short(rec), `${r.aa}${r.seq}`, r.seq, r.display || '', r.segment, r.plddt ?? '']));
  view.custom.forEach(g => recs.forEach((rec, i) => {
    const seqs = resolveSelection(g.tokens, rec, i === 0).seqs;
    add(g.text, g.color, rec, r => seqs.has(r.seq));
  }));
  activeMotifs().forEach(m => recs.forEach(rec => add(m.name, m.color, rec, r => m.generic.includes(r.generic))));
  if (rows.length === 1) return 'nothing to list: add a highlight or turn on a motif first';
  return saveFile(exportName('csv').replace('_snakeplot', '_selection'), toCsv(rows));
}));
motifGroup.addEventListener('click', e => {
  const btn = e.target.closest('button');
  if (!btn) return;
  const id = btn.dataset.motif;
  view.motifs.has(id) ? view.motifs.delete(id) : view.motifs.add(id);
  btn.classList.toggle('on', view.motifs.has(id));
  btn.setAttribute('aria-pressed', String(view.motifs.has(id)));
  plots.forEach(p => p.set('motifs', activeMotifs()));
  renderLegend();
  viewer?.mark(motifTargets());
});

// ------------------------------------------------------------------ routing
const tabs = createTabs(document.getElementById('tabs'), byEntry, { onChange: updateModeButtons });

// Show these receptors (entry names of one class): one page, or a comparison.
let routeRequest = 0;
async function show(entries) {
  const request = ++routeRequest;
  const [tpl, ...loaded] = await Promise.all([loadTemplate(byEntry.get(entries[0]).class), ...entries.map(loadReceptor)]);
  if (request !== routeRequest) return;   // another tab was clicked meanwhile
  const was = compareMode();
  recs = loaded; A = recs[0]; template = tpl;
  view.mode = !compareMode() ? 'single' : recs.length > 2 ? 'overlay' : view.compareAs;
  // Compare colouring only makes sense in a comparison; switch it on/off with it.
  if (compareMode() && !was) view.color = 'compare';
  if (!compareMode() && view.color === 'compare') view.color = 'segment';
  setOn(document.querySelector('.group[data-control="color"]'), view.color);
  tabs.show(entries);
  const fromList = document.documentElement.dataset.view !== 'receptor';
  document.documentElement.dataset.view = 'receptor';
  if (fromList) scrollTo(0, 0);
  tip.hidden = true;
  renderMotifButtons();
  await renderPlots();
  renderChips();
  await render3D();
}

function showIndex() {
  routeRequest++;   // drop a receptor that is still loading
  tabs.show([]);
  document.documentElement.dataset.view = 'index';
  document.title = 'GPCR Snake Plot';
  tip.hidden = true;
  scrollTo(0, 0);
  document.getElementById('search').focus();
}

async function route() {
  const hash = location.hash.slice(1);
  if (hash === 'all') return showIndex();
  // Names that do not exist, repeats and other classes are dropped.
  const names = [...new Set(hash.split('+'))].filter(e => byEntry.has(e));
  const entries = names.filter(e => byEntry.get(e).class === byEntry.get(names[0]).class).slice(0, MAX_COMPARE);
  await show(entries.length ? entries : [tabs.open[0]]);
}
addEventListener('hashchange', route);

// Toolbar buttons
function setOn(group, value) {
  group.querySelectorAll('button').forEach(b => b.classList.toggle('on', b.dataset.value === value));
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
  if (value === 'single') { location.hash = A.entry_name; return; }
  view.compareAs = value;
  if (!compareMode()) {
    const group = tabs.base;   // the remembered comparison, or just this receptor
    location.hash = (group.length > 1 ? group : [A.entry_name, defaultPartner()]).join('+');
    return;
  }
  view.mode = value;
  updateModeButtons();
  await renderPlots();
  await render3D();
}
// Who to compare with when nothing is ticked: another open tab of the class,
// else the next receptor in the family, else any of the class.
function defaultPartner() {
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
      if (control === 'color') renderLegend();
    }
  });
});

renderIndex(index, {
  list: document.getElementById('index-list'),
  search: document.getElementById('search'),
  summary: document.getElementById('index-summary'),
});
await route();
