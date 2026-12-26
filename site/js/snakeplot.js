// Draw the snake plot as SVG with D3 and handle hover / click on residues.
//
// Three uses:
//   single        one receptor
//   side by side  two of these plots, each with `partners` set to the other
//                 receptor (for the compare colouring)
//   overlay       one plot with `overlay: true` and 1 to 3 partners, drawn into the
//                 same template slots. With one partner, a bead whose amino
//                 acids differ is split, A's letter left, B's right. With more,
//                 a bead only has a letter if all of them share it.
//
// Some receptors may be the same GPCR (its AlphaFold model and uploaded structures of it).
// They share every bead, loops included, and form one "group" below.
//
// Uploaded structures: a residue the structure does not show is pale (r.missing), and one
// that differs from the human sequence has a small diamond (r.mutation).
//
// Every bead carries d.rs: its residue in the receptor and in each partner, in
// that order (null where there is none). onHover and onClick receive that list.
import { layoutReceptor } from './layout.js';
import { fillFor, isDark } from './colors.js';

const R = 8.5;   // bead radius (px)
const DOT = 3.2; // the same for loop residues when 3 or 4 different GPCRs are overlaid
const SPREAD = 5; // and how far apart their loops are drawn
const PAD = 24;  // margin around the drawing

// frame: optional {x0, x1, y0, y1} the drawing must cover. Passing the same
// frame for every receptor keeps the helices at the same place on screen when
// switching tabs, which shows that the template slots really are shared.
export function createSnakePlot(svgEl, receptor, template, {
  onHover, onClick, frame = null, color = 'segment', label = 'aa', partners = [], overlay = false, motifs = [],
  custom = [], colors = [],   // colors: overlay only, the receptor's and then each partner's
}) {
  const all = overlay ? [receptor, ...partners] : [receptor];
  const manyRecs = all.length > 2;   // 3 or 4 in one plot: letters only where all agree
  const entries = [...new Set(all.map(rec => rec.entry_name))];
  const groupOf = all.map(rec => entries.indexOf(rec.entry_name));
  const many = entries.length > 2;   // 3 or 4 different GPCRs: their loops are drawn as small dots
  // A group's colour: its receptor's, or grey if the group has several structures.
  const groupColors = entries.map((_, g) => {
    const members = colors.filter((__, k) => groupOf[k] === g);
    return members.length === 1 ? members[0] : 'var(--loop-edge)';
  });
  const bySeq = all.map(rec => new Map(rec.residues.map(r => [r.seq, r])));
  const svg = d3.select(svgEl);
  // custom: the user's highlight groups, [{color, seqs: Map(key -> Set of seq)}].
  // A later group wins over an earlier one.
  const state = { color, label, motifs, custom, selected: [], expanded: new Set() };
  const half = template.membrane_half_px;
  // Each partner's amino acid that belongs with residue r, for the compare colouring: by
  // generic number, or by residue number if the partner is the same GPCR.
  const lookups = partners.map(p => {
    const same = p.entry_name === receptor.entry_name;
    const map = new Map(p.residues.filter(r => same || r.generic).map(r => [same ? r.seq : r.generic, r]));
    return r => map.get(same ? r.seq : r.generic)?.aa;
  });
  const partnerAas = r => lookups.map(find => find(r));

  // Does this layout item sit in a fixed helix slot (rather than on a loop)?
  const slotOf = d => (d.kind === 'residue' && d.r.generic && template.slots[d.r.generic] ? d.r.generic : null);
  // Residue r of group g in the places of that group's receptors, and null everywhere else.
  const only = (r, g) => all.map((_, i) => (groupOf[i] === g ? bySeq[i].get(r.seq) : null));

  // items: the receptor's beads. ghosts: what only partners have (their loops,
  // and helix slots the receptor does not use). layouts: one per group.
  function buildItems() {
    const layouts = entries.map((_, g) => layoutReceptor(all[groupOf.indexOf(g)], template, state.expanded));
    // Loops of the same length would lie exactly on top of each other, so with 3
    // or 4 receptors each one's loops are shifted a little: outwards and sideways.
    if (many) layouts.forEach((layout, k) => layout.filter(d => !slotOf(d)).forEach(d => {
      d.x += (k - (entries.length - 1) / 2) * SPREAD;
      d.y += Math.sign(d.y) * k * SPREAD;
    }));
    const items = layouts[0], bySlot = new Map(), ghosts = [];
    items.forEach(d => {
      const slot = slotOf(d);
      d.rs = d.kind === 'residue' ? only(d.r, 0) : [];
      if (slot) bySlot.set(slot, d);
      d.minor = many && !slot;   // with 3 or 4, all loops are drawn alike: small dots in the receptor's colour
    });
    layouts.slice(1).forEach((layout, i) => layout.forEach(d => {
      const k = i + 1, slot = slotOf(d);
      if (slot && bySlot.has(slot)) { const rs = bySlot.get(slot).rs; only(d.r, k).forEach((r, n) => { if (r) rs[n] = r; }); return; }
      const ghost = { ...d, r: null, k, own: d.r, rs: d.kind === 'residue' ? only(d.r, k) : [], slot: !!slot,
        kind: d.kind === 'residue' ? 'ghost' : 'ghost-collapsed' };
      if (slot) bySlot.set(slot, ghost);
      ghosts.push(ghost);
    }));
    return { items, ghosts, layouts };
  }

  // The loops of one layout as separate stretches, each with the helix ends it joins.
  function loopRuns(layout) {
    const runs = [];
    let run = null;
    layout.forEach((d, i) => {
      if (slotOf(d)) { if (run) run.push(d); run = null; return; }
      if (!run) { run = i ? [layout[i - 1]] : []; runs.push(run); }
      run.push(d);
    });
    return runs;
  }

  function render() {
    const { items, ghosts, layouts } = buildItems();
    svg.selectAll('*').remove();

    const { x0, x1, y0, y1 } = bounds([...items, ...ghosts], half, frame);
    svg.attr('viewBox', `${x0} ${y0} ${x1 - x0} ${y1 - y0}`);

    // Membrane band with its two surfaces.
    svg.append('rect').attr('class', 'membrane')
      .attr('x', x0).attr('y', -half).attr('width', x1 - x0).attr('height', 2 * half);
    [-half, half].forEach(y => svg.append('line').attr('class', 'membrane-edge')
      .attr('x1', x0).attr('x2', x1).attr('y1', y).attr('y2', y));
    svg.append('text').attr('class', 'side-label').attr('text-anchor', 'end')
      .attr('x', x1 - 8).attr('y', -half - 10).text('Extracellular');
    svg.append('text').attr('class', 'side-label').attr('text-anchor', 'end')
      .attr('x', x1 - 8).attr('y', half + 18).text('Intracellular');

    // Helix names in a row along the top, above their columns.
    Object.entries(template.helices).forEach(([h, p]) => {
      svg.append('text').attr('class', 'helix-label').attr('x', p.X).attr('y', y0 + 18).text(`TM${h}`);
    });

    const line = d3.line().x(d => d.x).y(d => d.y).curve(d3.curveCatmullRom.alpha(0.5));

    // The receptor's chain: one line through every bead in sequence order.
    // In an overlay the helices share one grey line and every loop has its
    // receptor's colour (dashed for the partner when there are two).
    if (overlay) {
      const helices = items.filter(slotOf);
      svg.append('path').attr('class', 'chain').attr('d', d3.groups(helices, d => d.r.segment).map(([, ds]) => line(ds)).join(''));
      layouts.forEach((layout, k) => svg.append('path').style('stroke', groupColors[k])
        .attr('class', `chain loop-chain${k && !many ? ' ghost-chain' : ''}`)
        .attr('d', loopRuns(layout).map(run => line(run)).join('')));
    } else svg.append('path').attr('class', 'chain').attr('d', line(items));

    // Beads that only partners have.
    if (ghosts.length) {
      const g = svg.append('g').selectAll('g.ghost').data(ghosts).join('g')
        .attr('class', d => `ghost${d.kind === 'ghost-collapsed' ? ' collapsed' : ''}`)
        .attr('transform', d => `translate(${d.x},${d.y})`);
      // One colour if one GPCR has this residue, grey if several do.
      const colorOf = d => (new Set(groupOf.filter((_, i) => d.rs[i])).size > 1 ? 'var(--loop-edge)' : groupColors[d.k]);
      const big = d => (many ? d.slot : d.kind === 'ghost' && !!d.own.generic);
      g.append('circle').attr('r', d => (big(d) ? R : many && d.kind === 'ghost' ? DOT : 5)).attr('stroke', colorOf);
      if (many) {
        g.classed('minor', d => !big(d));
        folded(g.filter(d => d.kind === 'ghost-collapsed'), d => groupColors[d.k]);
      }
      if (!many) g.filter(big).append('text').attr('fill', colorOf).text(d => d.own.aa);
      if (!many) g.filter(d => d.kind === 'ghost-collapsed').append('text').attr('fill', colorOf).text(d => `+${d.count}`);
      if (many) g.filter(d => d.kind === 'ghost').each(function (d) { ring(this, d.own, big(d) ? R : DOT); });
      g.classed('missing', isMissing);
      markMutations(g);
      g.on('mouseenter mousemove', (event, d) => d.kind === 'ghost' && onHover(d.rs, event))
        .on('mouseleave', () => onHover(null))
        .on('click', (event, d) => {
          if (d.kind === 'ghost-collapsed') { state.expanded.add(d.id); render(); return; }
          onClick(d.rs);
        });
    }

    // Back-facing helix residues first, so front-facing ones sit on top.
    const ordered = [...items].sort((a, b) => (a.front === b.front ? 0 : a.front ? 1 : -1));
    const beads = svg.append('g').selectAll('g.bead').data(ordered).join('g')
      .attr('class', d => [
        'bead',
        d.kind === 'collapsed' ? 'collapsed' : '',
        d.front === false ? 'back' : '',
        d.minor ? 'minor' : '',
        isMissing(d) ? 'missing' : '',
        state.label === 'seq' ? 'small-text' : '',
      ].join(' '))
      .attr('transform', d => `translate(${d.x},${d.y})`);

    beads.append('circle').attr('r', d => (!d.minor ? R : d.kind === 'collapsed' ? 5 : DOT)).each(function (d) {
      if (d.minor) d3.select(this).style('stroke', groupColors[0]);
      if (d.kind !== 'residue') return;
      const c = paint(d.r);
      if ((d.minor || isMissing(d)) && !c.custom) { d3.select(this).attr('fill', 'var(--panel)'); return; }
      d3.select(this).attr('fill', c.fill).attr('stroke', c.stroke);
    });

    if (many) folded(beads.filter(d => d.kind === 'collapsed'), () => groupColors[0]);
    beads.classed('in-custom', d => d.kind === 'residue' && !!paint(d.r).custom);

    markMutations(beads);

    const textColor = d => {
      const c = d.kind === 'residue' && paint(d.r);
      return c && c.whiteText && (c.custom || !isMissing(d)) ? '#fff' : null;
    };
    // Split beads (overlay, amino acids differ): A's letter left, B's right.
    const split = d => overlay && !manyRecs && d.rs[1] && d.rs[1].aa !== d.r.aa && state.label === 'aa';
    beads.filter(d => !split(d)).append('text')
      .text(d => d.kind === 'collapsed' ? (many ? '' : `+${d.count}`) : manyRecs ? sharedLabel(d.rs) : labelFor(d.r))
      .attr('style', d => (textColor(d) ? `fill:${textColor(d)}` : null));
    const halves = beads.filter(split);
    halves.append('line').attr('class', 'split').attr('y1', -R + 1.5).attr('y2', R - 1.5);
    halves.append('text').attr('class', 'half').attr('x', -3.4).attr('fill', colors[0]).text(d => d.r.aa);
    halves.append('text').attr('class', 'half').attr('x', 3.4).attr('fill', colors[1]).text(d => d.rs[1].aa);

    beads.filter(d => d.kind === 'residue').each(function (d) { ring(this, d.r, d.minor ? DOT : R); });

    // Mark the x50 reference residue of each helix with its generic number.
    items.filter(d => d.kind === 'residue' && /^[1-8]x50$/.test(d.r.generic)).forEach(d => {
      svg.append('text').attr('class', 'x50-label')
        .attr('x', d.x - R - 3).attr('y', d.y + 3).attr('text-anchor', 'end').text(d.r.generic);
    });

    beads
      .on('mouseenter', function (event, d) {
        d3.select(this).classed('hover', true);
        if (d.kind === 'residue') onHover(d.rs, event);
      })
      .on('mousemove', (event, d) => d.kind === 'residue' && onHover(d.rs, event))
      .on('mouseleave', function () { d3.select(this).classed('hover', false); onHover(null); })
      .on('click', (event, d) => {
        if (d.kind === 'collapsed') { state.expanded.add(d.id); render(); return; }
        onClick(d.rs);
      });

    markSelected();
  }

  // Is this residue absent from an uploaded structure on screen (or, for a folded loop, all of it)?
  function isMissing(d) {
    if (!d.folded) return d.rs.some(r => r?.missing);
    const g = d.k || 0;
    return d.folded.every(r => only(r, g).some(x => x?.missing));
  }

  // A small diamond on residues that differ from the human sequence, and on folded loops that hold one.
  function markMutations(sel) {
    const has = rs => rs.some(r => r?.mutation);
    sel.filter(d => (d.folded ? d.folded.some(r => has(only(r, d.k || 0))) : has(d.rs))).append('path').attr('class', 'mutation-mark')
      .attr('d', 'M0-3.4L3.4 0L0 3.4L-3.4 0Z').attr('transform', d => (d.minor || (many && !d.slot && !d.r) ? 'translate(4,-4)' : `translate(${R * 0.75},${-R * 0.75})`));
  }

  // Bead colour: the user's highlight if the residue is in a group, else the colour mode.
  function paint(r) {
    const group = [...state.custom].reverse().find(g => g.seqs.get(receptor.key)?.has(r.seq));
    if (group) return { fill: group.color, stroke: d3.rgb(group.color).darker(1).formatHex(), whiteText: isDark(group.color), custom: true };
    return fillFor(r, state.color, partnerAas(r));
  }

  function labelFor(r) {
    if (state.label === 'seq') return r.seq;
    if (state.label === 'generic') return r.generic && r.generic.includes('x') ? r.generic.split('x')[1] : '';
    return r.aa;
  }

  // Motif rings: one coloured ring per active motif the residue belongs to
  // (a residue in two motifs, like N7x49, gets two rings).
  function ring(node, r, radius) {
    const hits = r.generic ? state.motifs.filter(m => m.generic.includes(r.generic)) : [];
    hits.forEach((m, i) => d3.select(node).insert('circle', ':first-child')
      .attr('class', 'motif-ring').attr('r', radius + 3 + i * 2.6).attr('stroke', m.color));
    if (hits.length) d3.select(node).classed('in-motif', true);
  }

  // 3 or 4 overlaid: a folded loop is a filled dot, as "+15" would not be readable.
  function folded(sel, colorOf) {
    sel.select('circle').style('fill', colorOf);
    sel.append('title').text(d => `${d.count} more residues: click to show`);
  }

  // The label if every receptor has the same one here, else nothing.
  function sharedLabel(rs) {
    const labels = rs.map(r => (r ? labelFor(r) : null));
    return labels.every(l => l != null && l === labels[0]) ? labels[0] : '';
  }

  function markSelected() {
    svg.selectAll('g.bead, g.ghost').classed('selected', d =>
      d.rs.some((r, k) => r && r.seq === state.selected[k]));
    svg.selectAll('.selected').raise();
  }

  // Expand a collapsed loop when the residue to select is hidden inside it.
  function reveal(rec, seq) {
    if (seq == null || !rec) return false;
    const shown = layoutReceptor(rec, template, state.expanded).some(d => d.kind === 'residue' && d.r.seq === seq);
    if (shown) return false;
    const r = rec.residues.find(x => x.seq === seq);
    if (!r) return false;
    const first = rec.residues.find(x => x.segment === r.segment);
    state.expanded.add(`${r.segment}-${first.seq}`);
    return true;
  }

  // Make sure every residue of the active motifs is visible (e.g. C45x50 in ECL2).
  function revealMotifs() {
    const generics = new Set(state.motifs.flatMap(m => m.generic));
    all.forEach(rec =>
      rec.residues.filter(r => generics.has(r.generic)).forEach(r => reveal(rec, r.seq)));
  }

  // ...and every residue of the user's highlight groups.
  function revealCustom() {
    state.custom.forEach(g => (g.seqs.get(receptor.key) || []).forEach(seq => reveal(receptor, seq)));
  }

  revealMotifs();
  revealCustom();
  render();
  return {
    set(key, value) {
      state[key] = value;
      if (key === 'motifs') revealMotifs();
      if (key === 'custom') revealCustom();
      render();
    },
    // seqs: the residue number to select in the receptor and, in an overlay, in each partner.
    select(seqs) {
      state.selected = seqs;
      const changed = all.filter((rec, k) => reveal(rec, seqs[k])).length;
      if (changed) render(); else markSelected();
    },
  };
}

// The box (in template px) that a layout needs, grown to cover `frame` if given.
export function bounds(items, half, frame = null) {
  const xs = items.map(d => d.x), ys = items.map(d => d.y);
  const b = {
    x0: Math.min(...xs) - PAD - 40, x1: Math.max(...xs) + PAD,
    y0: Math.min(...ys, -half) - PAD - 26, y1: Math.max(...ys, half) + PAD,
  };
  if (frame) {
    b.x0 = Math.min(b.x0, frame.x0); b.x1 = Math.max(b.x1, frame.x1);
    b.y0 = Math.min(b.y0, frame.y0); b.y1 = Math.max(b.y1, frame.y1);
  }
  return b;
}
