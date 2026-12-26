// The 3D viewer (Mol*). Loads AlphaFold models and uploaded structures together, and
// lets the snake plot focus, highlight and pick residues by (model index, residue number).
// Models come from the pipeline already superposed on the class reference, and
// uploads.js puts uploaded structures there too, so they sit on top of each other.
//
// A model is either { file, view }, an AlphaFold model to fetch from this site, or
// { text, view, asym, labelOf, seqOf, parts }, an uploaded structure made in uploads.js.
//
// The Mol* "viewer" bundle does not export its query helpers, so residues
// are found by walking the loaded structure directly (residueLoci below).

export async function createViewer3D(el, { onPick }) {
  let model = null;
  let models = [];          // everything loaded, in order
  let hidden = new Set();   // numbers of the models switched off
  const viewer = await molstar.Viewer.create(el, {
    layoutIsExpanded: false,
    layoutShowControls: false,
    layoutShowRemoteState: false,
    layoutShowSequence: false,
    layoutShowLog: false,
    layoutShowLeftPanel: false,
    viewportShowExpand: false,
    viewportShowSelectionMode: false,
    viewportShowAnimation: false,
    viewportShowTrajectoryControls: false,
    collapseLeftPanel: true,
  });
  const plugin = viewer.plugin;

  // Turn the model so it matches the snake plot: membrane horizontal,
  // extracellular side up, TM1 on the left. The vectors come from the pipeline.
  function orient(durationMs = 0) {
    const v = model?.view;
    if (!v) return plugin.managers.camera.reset();
    const camera = plugin.canvas3d.camera;
    const distance = 95;  // Å from the bundle centre, enough to fit the TM bundle
    const position = v.target.map((t, i) => t + v.toward_camera[i] * distance);
    camera.setState({ ...camera.getSnapshot(), target: v.target, position, up: v.up }, durationMs);
  }

  // White background (Mol* colours are 0xRRGGBB numbers).
  plugin.canvas3d?.setProps({ renderer: { backgroundColor: 0xffffff } });

  // Replace what is shown with these models. colors: one 0xRRGGBB per model
  // to paint each receptor in a single colour; null for pLDDT colours (AlphaFold only).
  // keepView: leave the camera where it is. comparing: tint each structure's other parts in its colour.
  async function load(list, colors, { keepView = false, comparing = false } = {}) {
    const camera = keepView && plugin.canvas3d.camera.getSnapshot();
    model = list[0];
    models = [];
    hidden = new Set();
    await plugin.clear();
    for (const [i, m] of list.entries()) {
      if (m.text) await loadUpload(m, colors[i], comparing);
      else {
        await viewer.loadStructureFromUrl(m.file, 'mmcif', false);
        if (colors[i] != null) await plugin.managers.structure.component.updateRepresentationsTheme(
          current()[i].components, { color: 'uniform', colorParams: { value: colors[i] } });
      }
    }
    models = list;
    if (camera) plugin.canvas3d.camera.setState(camera, 0); else orient();
  }
  const current = () => plugin.managers.structure.hierarchy.current.structures;

  // An uploaded structure: one Mol* "component" per part, so each can be hidden.
  async function loadUpload(m, color, comparing) {
    const build = plugin.builders.structure;
    const data = await plugin.builders.data.rawData({ data: m.text, label: 'Your structure' });
    const trajectory = await build.parseTrajectory(data, 'mmcif');
    const structure = await build.createStructure(await build.createModel(trajectory));
    let other = 0;
    m.refs = new Map();   // part id -> its Mol* component
    for (const part of m.parts) {
      const component = await build.tryCreateComponent(structure, {
        type: { name: 'script', params: { language: 'mol-script',
          expression: `(sel.atom.atom-groups :chain-test (set.has (set ${part.asyms.join(' ')}) atom.label_asym_id))` } },
        nullIfEmpty: true, label: part.name }, `part-${part.id}`);
      if (!component) continue;
      m.refs.set(part.id, component.ref);
      const add = (type, colorTheme, colorParams, typeParams) => build.representation.addRepresentation(component,
        { type, color: colorTheme, colorParams, typeParams });
      if (part.kind === 'receptor') await add('cartoon', 'uniform', { value: color });
      else if (part.kind === 'protein' || part.kind === 'fusion') {
        // In a comparison, a pale version of the receptor's colour shows which structure it belongs to.
        const value = comparing ? mix(color, 0xffffff, 0.6) : part.kind === 'fusion' ? 0xc4c9d2 : OTHERS[other++ % OTHERS.length];
        await add('cartoon', 'uniform', { value });
        if (part.short) await add('ball-and-stick', 'uniform', { value }, { sizeFactor: 0.15 });   // a peptide ligand
      } else await add('ball-and-stick', 'element-symbol', { carbonColor: { name: 'uniform',
        params: { value: part.kind === 'additive' ? 0xb9bec8 : comparing ? mix(color, 0x000000, 0.25) : 0x1f9d55 } } },
        { sizeFactor: part.kind === 'ligand' ? 0.25 : 0.12 });
    }
  }
  const structures = () => plugin.managers.structure.hierarchy.current.structures.map(s => s.cell.obj?.data);

  // A Mol* "loci" (selection) covering every atom of one residue of model `index`.
  // Uploaded structures have their own numbering inside the viewer: labelOf translates.
  function residueLoci(index, seq) {
    const s = structures()[index], m = models[index];
    const label = m?.labelOf ? m.labelOf.get(seq) : seq;
    if (!s || !m || label == null) return null;   // also while a model is still loading
    const elements = [];
    for (const unit of s.units) {
      const h = unit.model.atomicHierarchy;
      if (m.asym && chainOf(unit, 0) !== m.asym) continue;
      const idx = [];
      for (let i = 0; i < unit.elements.length; i++) {
        const res = h.residueAtomSegments.index[unit.elements[i]];
        if (h.residues.label_seq_id.value(res) === label) idx.push(i);
      }
      if (idx.length) elements.push({ unit, indices: Int32Array.from(idx) });
    }
    return elements.length ? { kind: 'element-loci', structure: s, elements } : null;
  }

  // The chain id of one atom of a unit.
  const chainOf = (unit, i) => {
    const h = unit.model.atomicHierarchy;
    return h.chains.label_asym_id.value(h.chainAtomSegments.index[unit.elements[i]]);
  };

  // Read the residue number back out of a loci that Mol* hands us on click.
  function seqFromLoci(loci, m) {
    if (!loci || loci.kind !== 'element-loci' || !loci.elements.length) return null;
    const { unit, indices } = loci.elements[0];
    const first = typeof indices === 'number' ? intervalStart(indices) : indices[0];
    const res = unit.model.atomicHierarchy.residueAtomSegments.index[unit.elements[first]];
    const label = unit.model.atomicHierarchy.residues.label_seq_id.value(res);
    if (!m.seqOf) return label;
    return chainOf(unit, first) === m.asym ? m.seqOf.get(label) : null;   // null: a ligand, a G protein...
  }

  plugin.behaviors.interaction.click.subscribe(({ current }) => {
    const s = current.loci?.structure;
    if (!s) return;
    const index = Math.max(structures().findIndex(x => x === s || x === s.root), 0);
    const seq = models[index] ? seqFromLoci(current.loci, models[index]) : null;
    if (seq != null) onPick(index, seq);
  });

  // targets: [{index, seq}, ...]; entries with seq == null or a hidden model are skipped.
  const lociFor = targets => targets.filter(t => t.seq != null && !hidden.has(t.index))
    .map(t => residueLoci(t.index, t.seq)).filter(Boolean);

  return {
    load,
    // Show or hide model number `index` without loading it again.
    setVisible(index, on) {
      const s = current()[index];
      if (!s) return;
      on ? hidden.delete(index) : hidden.add(index);
      plugin.managers.structure.hierarchy.toggleVisibility([s], on ? 'show' : 'hide');
    },
    // The same for one part of an uploaded structure. Call it after setVisible, which
    // switches all parts of the structure.
    setPartVisible(index, id, on) {
      const ref = models[index]?.refs?.get(id);
      const c = current()[index]?.components.find(x => x.cell.transform.ref === ref);
      if (c) plugin.managers.structure.hierarchy.toggleVisibility([c], on ? 'show' : 'hide');
    },
    resize() { viewer.handleResize(); },
    focus(targets) {
      const all = lociFor(targets);
      if (!all.length) return;
      plugin.managers.interactivity.lociSelects.deselectAll();
      all.forEach(loci => plugin.managers.interactivity.lociSelects.select({ loci }));
      plugin.managers.structure.focus.setFromLoci(all[0]);   // side chain + neighbours as sticks
      plugin.managers.camera.focusLoci(all[0], { extraRadius: 11, durationMs: 400 });
    },
    // Show a set of residues (e.g. a motif) as selected, without moving the camera.
    mark(targets) {
      plugin.managers.interactivity.lociSelects.deselectAll();
      lociFor(targets).forEach(loci => plugin.managers.interactivity.lociSelects.select({ loci }));
    },
    highlight(targets) {
      plugin.managers.interactivity.lociHighlights.clearHighlights();
      lociFor(targets || []).forEach(loci => plugin.managers.interactivity.lociHighlights.highlight({ loci }));
    },
    reset() {
      plugin.managers.interactivity.lociSelects.deselectAll();
      plugin.managers.structure.focus.clear();
      orient(400);
    },
  };
}

// Colours for the other proteins of an uploaded structure.
const OTHERS = [0xd9b26f, 0x9cc29a, 0xc39ac9, 0x8fb9c9, 0xd99a8f, 0xb7b06a];
// Blend two 0xRRGGBB colours; t = 0 gives a, 1 gives b.
const mix = (a, b, t) => [16, 8, 0].reduce((c, s) => c | (Math.round(((a >> s) & 255) * (1 - t) + ((b >> s) & 255) * t) << s), 0);

// Mol* stores a contiguous index range as two 32-bit ints packed into one
// float64 (its "Interval" type). This unpacks the first index.
const f64 = new Float64Array(1);
const i32 = new Int32Array(f64.buffer);
function intervalStart(packed) { f64[0] = packed; return i32[0]; }
