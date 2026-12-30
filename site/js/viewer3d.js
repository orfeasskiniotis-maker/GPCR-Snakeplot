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
  // whole: fit everything that is shown, otherwise the helix bundle. The camera is set through Mol*'s own reset,
  // because Mol* still resets it to the whole model a moment after a load, which would undo a direct change.
  function orient({ durationMs = 0, whole = false } = {}) {
    const v = model?.view;
    if (!v) return plugin.managers.camera.reset();
    plugin.canvas3d.requestCameraReset({ durationMs, snapshot: (scene, camera) => {
      const { center, radius } = scene.boundingSphereVisible;
      if (whole) return camera.getFocus(center, radius, v.up, v.toward_camera.map(x => -x));
      const { width, height } = camera.viewport, slope = Math.tan(camera.state.fov / 2);
      const distance = Math.max(BUNDLE.height / 2 / slope, BUNDLE.width / 2 / slope / (width / height || 1));
      return { target: v.target, position: v.target.map((t, i) => t + v.toward_camera[i] * distance), up: v.up,
        radius: radius + Math.hypot(...v.target.map((t, i) => t - center[i])) };   // so that nothing is cut off
    } });
  }

  // Mol* can draw the residue in focus and its neighbours itself, but only with their backbone and in the
  // colours of the ribbon. Switch that off: updateSticks() below draws them.
  const focusBehavior = [...plugin.state.behaviors.cells.values()]
    .find(c => c.transform.transformer.definition.name === 'create-structure-focus-representation');
  await plugin.state.updateBehavior(focusBehavior.transform.transformer, old => { old.components = []; });

  // Colours per residue, for the folded domains: paint() below fills painted[model] and switches to this colouring.
  // Uploaded structures have numbers and chains of their own, hence the look-up through the model.
  let painted = [], own = [], version = 0;   // own: the colouring a model was loaded with
  const residueColor = (index, unit, element) => {
    const h = unit.model.atomicHierarchy, m = models[index];
    const label = h.residues?.label_seq_id.value(h.residueAtomSegments.index[element]);
    return painted[index]?.get(m?.seqOf ? m.seqOf.get(label) : label) ?? 0xcccccc;
  };
  for (let index = 0; index < MAX_MODELS; index++) plugin.representation.structure.themes.colorThemeRegistry.add({
    name: `page-${index}`, label: 'Folded domains', category: 'Misc', defaultValues: { version: 0 }, isApplicable: () => true,
    getParams: () => ({ version: { type: 'number', defaultValue: 0 } }),
    factory(ctx, props) {
      return { factory: this.factory, granularity: 'group', props, description: 'Folded domains',
        color: at => (at.kind === 'element-location' ? residueColor(index, at.unit, at.element)
          : at.kind === 'bond-location' ? residueColor(index, at.aUnit, at.aUnit.elements[at.aIndex]) : 0xcccccc) };
    },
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
    marked = [];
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
    painted = [];
    own = list.map((m, i) => ribbon(i).map(c => c.representations[0]?.cell.transform.params.colorTheme)[0]);
    if (camera) plugin.canvas3d.requestCameraReset({ snapshot: camera, durationMs: 0 }); else orient();
  }
  const current = () => plugin.managers.structure.hierarchy.current.structures;

  // The Mol* components with the receptor's ribbon in model `index`.
  const ribbon = index => {
    const all = current()[index]?.components || [], ref = models[index]?.refs?.get(models[index].parts.find(p => p.kind === 'receptor').id);
    return models[index]?.refs ? all.filter(c => c.cell.transform.ref === ref) : all.filter(c => ![...sticks.values()].includes(c.cell.transform.ref));
  };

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
    const first = typeof indices === 'number' ? interval(indices)[0] : indices[0];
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

  // Side chains as sticks coloured by atom: thick for the marked residues, thin and see-through for the neighbours of
  // whatever is in focus (the last selected residue, or a ligand clicked in 3D). The backbone is left to the
  // ribbon. C-alphas are kept, to join the side chain to the ribbon; for a glycine that is all there is, a ball.
  let marked = [];                       // the residues to draw: [{ index, seq, color }]
  let sticks = new Map();                // what is drawn: a description of it -> its Mol* component
  let again = false, drawing = null;     // Mol* needs a moment, so draw one after the other and skip to the latest
  function drawSticks() {
    again = true;
    drawing ??= (async () => {
      try { while (again) { again = false; await updateSticks(); } }
      finally { drawing = null; }
    })();
  }
  plugin.managers.structure.focus.behaviors.current.subscribe(drawSticks);

  // The components wanted now: [{ index, label, expression, type, color, colorParams, typeParams }].
  function wantedSticks() {
    const out = [], groups = new Map();   // "model/colour" -> { index, color, labels }
    marked.filter(t => t.seq != null && !hidden.has(t.index) && models[t.index]).forEach(({ index, seq, color }) => {
      const m = models[index], label = m.labelOf ? m.labelOf.get(seq) : seq;
      if (label == null) return;   // not resolved in this structure
      const id = `${index}/${color}`;
      if (!groups.has(id)) groups.set(id, { index, color, labels: new Set() });
      groups.get(id).labels.add(label);
    });
    const thick = [];   // per model, what the thick sticks cover
    groups.forEach(({ index, color, labels }) => {
      const numbers = [...labels].sort((a, b) => a - b).join(' '), { asym } = models[index];
      const residues = `(sel.atom.atom-groups ${asym ? `:chain-test (= atom.label_asym_id ${asym}) ` : ''}` +
        `:residue-test (set.has (set ${numbers}) atom.label_seq_id))`;
      (thick[index] ??= []).push(residues);
      out.push({ index, label: 'Selected and highlighted residues', expression: withoutBackbone(residues),
        type: 'ball-and-stick', typeParams: { sizeFactor: 0.26 }, ...atomColors(color) });
    });

    const loci = plugin.managers.structure.focus.current?.loci;
    const index = loci ? structures().findIndex(x => x && (x === loci.structure || x === loci.structure.root)) : -1;
    if (models[index] && !hidden.has(index)) {
      const near = withoutBackbone(`(sel.atom.include-surroundings ${atomsOf(loci)} :radius 5 :as-whole-residues true)`);
      const covered = [atomsOf(loci), ...(thick[index] || [])];
      out.push({ index, label: 'Nearby residues', expression: covered.reduce((e, x) => `(sel.atom.except-by ${e} :by ${x})`, near),
        type: 'ball-and-stick', typeParams: { sizeFactor: 0.16, alpha: 0.6 }, ...atomColors(PALE_GREY) });
      out.push({ index, label: 'Interactions', expression: near, type: 'interactions', color: 'interaction-type' });
    }
    return out;
  }
  // The atoms of a loci, by their number in the file.
  function atomsOf(loci) {
    const ids = loci.elements.flatMap(({ unit, indices }) => {
      const list = typeof indices === 'number' ? d3.range(...interval(indices)) : [...indices];
      return list.map(i => unit.model.atomicConformation.atomId.value(unit.elements[i]));
    });
    return `(sel.atom.atom-groups :atom-test (set.has (set ${ids.join(' ')}) atom.id))`;
  }

  // Draw what is wanted, making only the components that change.
  async function updateSticks() {
    const next = new Map(), { builders } = plugin;
    for (const { index, label, expression, ...style } of wantedSticks()) {
      const key = `${index}/${JSON.stringify(style)}/${expression}`;
      if (sticks.has(key)) { next.set(key, sticks.get(key)); continue; }
      const structure = current()[index]?.cell;
      if (!structure) continue;
      const component = await builders.structure.tryCreateComponent(structure, {
        type: { name: 'script', params: { language: 'mol-script', expression } }, nullIfEmpty: true, label }, `sticks-${key}`);
      if (!component) continue;
      await builders.structure.representation.addRepresentation(component, style);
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
    // Turn back to the opening view, of the helix bundle or of the whole model.
    look: ({ whole = false } = {}) => models.length && orient({ whole, durationMs: 400 }),
    // Everything that is marked in 3D, replacing what was marked before:
    //   atoms   [{ index, seq, color }] side chains as sticks coloured by atom, with carbons in `color` (0xRRGGBB)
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
      marked = atoms;
      drawSticks();
    },
    // Colour the ribbon of model `index` by residue: Map(residue number -> 0xRRGGBB), or null for the colours it came with.
    async paint(index, colors) {
      if (!models[index] || (!colors && !painted[index])) return;
      painted[index] = colors;
      const theme = colors ? { color: `page-${index}`, colorParams: { version: ++version } } : { color: own[index].name, colorParams: own[index].params };
      await plugin.managers.structure.component.updateRepresentationsTheme(ribbon(index), theme);
    },
    // Move the camera so that these residues are in view, with some of what is around them.
    zoomTo(targets) {
      const loci = lociFor(targets);
      if (loci.length) plugin.managers.camera.focusLoci(loci, { extraRadius: 30, durationMs: 400 });
    },
    highlight(targets) {
      plugin.managers.interactivity.lociHighlights.clearHighlights();
      lociFor(targets || []).forEach(loci => plugin.managers.interactivity.lociHighlights.highlight({ loci }));
    },
  };
}

const BUNDLE = { width: 62, height: 78 };   // Å, what the opening view shows
const MAX_MODELS = 5;   // four compared
// Mol*'s colouring by atom (oxygen red, nitrogen blue, sulphur yellow) with this carbon colour.
const atomColors = carbon => ({ color: 'element-symbol', colorParams: { carbonColor: { name: 'uniform', params: { value: carbon } } } });
const PALE_GREY = 0xb4bac5;   // carbons of neighbours
// A selection without the backbone of its proteins. (A ligand can have atoms of the same names: they stay.)
const withoutBackbone = expression => `(sel.atom.except-by ${expression} :by (sel.atom.atom-groups ` +
  ':entity-test (= atom.entity-type polymer) :atom-test (set.has (set N C O OXT H HN H1 H2 H3 HA HA2 HA3 HXT) atom.label_atom_id)))';
// Colours for the other proteins of an uploaded structure.
const OTHERS = [0xd9b26f, 0x9cc29a, 0xc39ac9, 0x8fb9c9, 0xd99a8f, 0xb7b06a];
// Blend two 0xRRGGBB colours; t = 0 gives a, 1 gives b.
const mix = (a, b, t) => [16, 8, 0].reduce((c, s) => c | (Math.round(((a >> s) & 255) * (1 - t) + ((b >> s) & 255) * t) << s), 0);

// Mol* stores a contiguous index range as two 32-bit ints packed into one
// float64 (its "Interval" type). This unpacks them: [first, last + 1].
const f64 = new Float64Array(1);
const i32 = new Int32Array(f64.buffer);
function interval(packed) { f64[0] = packed; return [i32[0], i32[1]]; }
