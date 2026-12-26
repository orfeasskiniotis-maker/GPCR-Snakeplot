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

  // Around the selected residue Mol* shows the neighbours as thin sticks. The selected residue itself is
  // drawn by drawSticks() below, so switch off Mol*'s own version.
  const focusBehavior = [...plugin.state.behaviors.cells.values()]
    .find(c => c.transform.transformer.definition.name === 'create-structure-focus-representation');
  await plugin.state.updateBehavior(focusBehavior.transform.transformer, old => {
    old.components = ['surroundings', 'interactions'];
  });

  // White background (Mol* colours are 0xRRGGBB numbers).
  plugin.canvas3d?.setProps({ renderer: { backgroundColor: 0xffffff } });

  // Replace what is shown with these models. colors: one 0xRRGGBB per model
  // to paint each receptor in a single colour; null for pLDDT colours (AlphaFold only).
  // keepView: leave the camera where it is. comparing: tint each structure's other parts in its colour.
  async function load(list, colors, { keepView = false, comparing = false } = {}) {
    const camera = keepView && plugin.canvas3d.camera.getSnapshot();
    model = list[0];
    models = [];              // show() does nothing until the load is done
    hidden = new Set();
    wanted = null;
    await drawing;
    sticks = new Map();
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

  // Runs after Mol*'s own click handling, so what onPick shows replaces what Mol* focused.
  plugin.behaviors.interaction.click.subscribe(({ current, modifiers }) => {
    const s = current.loci?.structure;
    if (!s) return;
    const index = Math.max(structures().findIndex(x => x === s || x === s.root), 0);
    const seq = models[index] ? seqFromLoci(current.loci, models[index]) : null;
    if (seq != null) onPick(index, seq, modifiers);
  });

  // targets: [{index, seq}, ...]; entries with seq == null or a hidden model are skipped.
  const lociFor = targets => targets.filter(t => t.seq != null && !hidden.has(t.index))
    .map(t => residueLoci(t.index, t.seq)).filter(Boolean);

  // Residues as sticks coloured by atom. Residues of one model with the same carbon colour are
  // one Mol* component, and only the components that change are made again.
  let sticks = new Map();                // "model/colour/residues" -> its Mol* component
  let wanted = null, drawing = null;     // Mol* needs a moment, so draw one after the other and skip to the latest
  function drawSticks(targets) {
    wanted = targets;
    drawing ??= (async () => {
      try { while (wanted) { const next = wanted; wanted = null; await updateSticks(next); } }
      finally { drawing = null; }
    })();
  }
  async function updateSticks(targets) {
    const groups = new Map(), list = models;   // "model/colour" -> { index, color, labels }
    targets.filter(t => t.seq != null && !hidden.has(t.index) && list[t.index]).forEach(({ index, seq, color }) => {
      const m = list[index], label = m.labelOf ? m.labelOf.get(seq) : seq;
      if (label == null) return;   // not resolved in this structure
      const id = `${index}/${color}`;
      if (!groups.has(id)) groups.set(id, { index, color, labels: new Set() });
      groups.get(id).labels.add(label);
    });
    const next = new Map();
    for (const [id, { index, color, labels }] of groups) {
      const numbers = [...labels].sort((a, b) => a - b).join(' '), key = `${id}/${numbers}`;
      const structure = current()[index]?.cell;
      if (sticks.has(key) || !structure) { if (structure) next.set(key, sticks.get(key)); continue; }
      const chain = list[index].asym ? `:chain-test (= atom.label_asym_id ${list[index].asym}) ` : '';
      const component = await plugin.builders.structure.tryCreateComponent(structure, {
        type: { name: 'script', params: { language: 'mol-script',
          expression: `(sel.atom.atom-groups ${chain}:residue-test (set.has (set ${numbers}) atom.label_seq_id))` } },
        nullIfEmpty: true, label: 'Selected and highlighted residues' }, `sticks-${key}`);
      if (!component) continue;
      const { name, params } = atomColors(color);
      await plugin.builders.structure.representation.addRepresentation(component,
        { type: 'ball-and-stick', typeParams: { sizeFactor: 0.26 }, color: name, colorParams: params });
      next.set(key, component.ref);
    }
    // The old ones go last, so that nothing flickers.
    const old = [...sticks].filter(([key]) => !next.has(key));
    sticks = next;
    if (!old.length) return;
    const change = plugin.state.data.build();
    old.forEach(([, ref]) => change.delete(ref));
    await change.commit();
  }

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
    // Everything that is marked in 3D, replacing what was marked before:
    //   atoms   [{ index, seq, color }] sticks coloured by atom, with carbons in `color` (0xRRGGBB)
    //   tint    [{ index, seq }]        painted in Mol*'s selection colour (motifs)
    //   around  [{ index, seq }]        the neighbours of the first of these that the models have are shown too
    // moveCamera: also zoom in on `around`.
    show({ atoms = [], tint = [], around = [] }, { moveCamera = false } = {}) {
      if (!models.length) return;   // still loading; main.js calls again afterwards
      const { interactivity, structure, camera } = plugin.managers;
      interactivity.lociSelects.deselectAll();
      lociFor(tint).forEach(loci => interactivity.lociSelects.select({ loci }));
      const [centre] = lociFor(around);
      if (centre) structure.focus.setFromLoci(centre); else structure.focus.clear();
      if (centre && moveCamera) camera.focusLoci(centre, { extraRadius: 11, durationMs: 400 });
      drawSticks(atoms);
    },
    highlight(targets) {
      plugin.managers.interactivity.lociHighlights.clearHighlights();
      lociFor(targets || []).forEach(loci => plugin.managers.interactivity.lociHighlights.highlight({ loci }));
    },
  };
}

// Mol*'s colouring by atom (oxygen red, nitrogen blue, sulphur yellow) with this carbon colour.
const atomColors = carbon => ({ name: 'element-symbol', params: { carbonColor: { name: 'uniform', params: { value: carbon } } } });
// Colours for the other proteins of an uploaded structure.
const OTHERS = [0xd9b26f, 0x9cc29a, 0xc39ac9, 0x8fb9c9, 0xd99a8f, 0xb7b06a];
// Blend two 0xRRGGBB colours; t = 0 gives a, 1 gives b.
const mix = (a, b, t) => [16, 8, 0].reduce((c, s) => c | (Math.round(((a >> s) & 255) * (1 - t) + ((b >> s) & 255) * t) << s), 0);

// Mol* stores a contiguous index range as two 32-bit ints packed into one
// float64 (its "Interval" type). This unpacks the first index.
const f64 = new Float64Array(1);
const i32 = new Int32Array(f64.buffer);
function intervalStart(packed) { f64[0] = packed; return i32[0]; }
