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
// Loops and termini are boxes with a name until they are opened (layout.js, loops.js). Which ones
// are open is the page's choice, passed in as `opened`, so that all plots on it open together.
//
// Uploaded structures: a residue the structure does not show is pale (r.missing), and one
// that differs from the human sequence has a small diamond (r.mutation).
//
// Every bead carries d.rs: its residue in the receptor and in each partner, in
// that order (null where there is none). onHover and onClick receive that list and the event.
import { layoutPlot, boxWidth } from './layout.js';
import { shapePath, BEAD as R } from './loops.js';
import { inMotif, unlikeMotif } from './motifs.js';
import { fillFor, isDark, plddtColor } from './colors.js';

const PAD = 24;  // margin around the drawing

// frame: optional {x0, x1, y0, y1} the drawing must cover. Passing the same
// frame for every receptor keeps the helices at the same place on screen when
// switching tabs, which shows that the template slots really are shared.
export function createSnakePlot(svgEl, receptor, template, {
  onHover, onClick, onPart, onElement, onDomain, onDomainName, onDomainHover, frame = null, color = 'segment', label = 'aa', partners = [], overlay = false, motifs = [],
  custom = [], colors = [],   // colors: overlay only, the receptor's and then each partner's
  lit = new Set(),            // ids of the domains highlighted in 3D
  // onDomain(elements): a domain's block was clicked. onDomainName(domain): its name. onDomainHover(domain, event), with null when it ends.
  opened = { parts: new Set(), elements: new Set() },   // see layoutPlot. onPart(name) and onElement(id): one was clicked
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
  const members = g => all.filter((_, i) => groupOf[i] === g);   // the receptors of group g
  const bySeq = all.map(rec => new Map(rec.residues.map(r => [r.seq, r])));
  const svg = d3.select(svgEl);
  // custom: the user's highlight groups, [{color, seqs: Map(key -> Set of seq)}].
  // A later group wins over an earlier one.
  // selected: one list of residue numbers per selected residue, see select() below.
  const state = { color, label, motifs, custom, selected: [], opened, frame, lit };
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
  const slotOf = d => (/^(TM|H8)/.test(d.r.segment) && template.slots[d.r.generic] ? d.r.generic : null);
  // Residue r of group g in the places of that group's receptors, and null everywhere else.
  const only = (r, g) => all.map((_, i) => (groupOf[i] === g ? bySeq[i].get(r.seq) : null));

  // items: the receptor's beads. ghosts: what only partners have (their loops,
  // and helix slots the receptor does not use). parts: the loops and termini.
  function buildItems() {
    const { layouts, parts, points } = layoutPlot(entries.map((_, g) => all[groupOf.indexOf(g)]), template, state.opened);
    const beadsOf = ({ helix, loops }) => [...helix, ...loops];
    const items = beadsOf(layouts[0]), bySlot = new Map(), ghosts = [];
    items.forEach(d => {
      const slot = slotOf(d);
      d.rs = only(d.r, 0);
      if (slot) bySlot.set(slot, d);
      d.minor = many && !slot;   // with 3 or 4, all loops are drawn alike: small dots in the receptor's colour
    });
    layouts.slice(1).forEach((layout, i) => beadsOf(layout).forEach(d => {
      const k = i + 1, slot = slotOf(d);
      if (slot && bySlot.has(slot)) { const rs = bySlot.get(slot).rs; only(d.r, k).forEach((r, n) => { if (r) rs[n] = r; }); return; }
      const ghost = { ...d, r: null, k, own: d.r, rs: only(d.r, k), minor: many && !slot };
      if (slot) bySlot.set(slot, ghost);
      ghosts.push(ghost);
    }));
    return { items, ghosts, layouts, parts, points };
  }

  function render() {
    const { items, ghosts, layouts, parts, points } = buildItems();
    const focused = document.activeElement?.closest?.('[data-focus]');   // keep the keyboard focus on a box when redrawing
    const focus = focused && svgEl.contains(focused) ? focused.dataset.focus : null;
    svg.selectAll('*').remove();

    const { x0, x1, y0, y1 } = bounds(points, half, state.frame);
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

    // The chain: a line through the helix beads in sequence order. Between TM7 and helix 8 it
    // goes on, elsewhere a loop or its box joins the helices.
    const own = items.filter(d => slotOf(d));
    svg.append('path').attr('class', 'chain').attr('d', d3.groups(own, d => d.r.segment).map(([, ds]) => line(ds)).join(''));
    const shared = new Set(own.map(slotOf));
    layouts.forEach((layout, g) => {
      // Where a partner's helix is longer, the extra beads get a line in its colour.
      if (g) d3.groups(layout.helix, d => d.r.segment).forEach(([, ds]) => ds.slice(1).forEach((d, i) => {
        if (!shared.has(slotOf(d)) || !shared.has(slotOf(ds[i]))) svg.append('path').attr('class', 'chain loop-chain').style('stroke', groupColors[g]).attr('d', line([ds[i], d]));
      }));
      const tail = layout.helix.filter(d => d.r.segment === 'TM7').slice(-1), h8 = layout.helix.find(d => d.r.segment === 'H8');
      const linked = layout.loops.filter(d => d.r.segment === 'ICL4');
      if (tail.length && h8) svg.append('path').attr('class', 'chain').attr('d', line([...tail, ...linked, h8]))
        .style('stroke', overlay && linked.length ? groupColors[g] : null);
    });
    drawParts(parts, line);
    if (state.motifs.some(m => m.bonds)) drawDisulfides(layouts, parts);

    // Beads that only partners have.
    if (ghosts.length) {
      const g = svg.append('g').selectAll('g.ghost').data(ghosts).join('g')
        .attr('class', d => `ghost${d.minor ? ' minor' : ''}`)
        .attr('transform', place);
      // One colour if one GPCR has this residue, grey if several do.
      const colorOf = d => (new Set(groupOf.filter((_, i) => d.rs[i])).size > 1 ? 'var(--loop-edge)' : groupColors[d.k]);
      g.append('circle').attr('r', radius).attr('stroke', colorOf);
      if (!many) g.append('text').attr('fill', colorOf).text(d => d.own.aa);
      if (many) g.each(function (d) { ring(this, d.rs, radius(d)); });
      g.classed('missing', isMissing);
      markMutations(g);
      g.on('mouseenter mousemove', (event, d) => onHover(d.rs, event))
        .on('mouseleave', () => onHover(null))
        .on('click', (event, d) => onClick(d.rs, event));
    }

    // Back-facing helix residues first, so front-facing ones sit on top.
    const ordered = [...items].sort((a, b) => (a.front === b.front ? 0 : a.front ? 1 : -1));
    const beads = svg.append('g').selectAll('g.bead').data(ordered).join('g')
      .attr('class', d => [
        'bead',
        d.front === false ? 'back' : '',
        d.minor ? 'minor' : '',
        isMissing(d) ? 'missing' : '',
        state.label === 'seq' ? 'small-text' : '',
      ].join(' '))
      .attr('transform', place);

    beads.append('circle').attr('r', radius).each(function (d) {
      if (d.minor) d3.select(this).style('stroke', groupColors[0]);
      const c = paint(d.r);
      if ((d.minor || isMissing(d)) && !c.custom) { d3.select(this).attr('fill', 'var(--panel)'); return; }
      d3.select(this).attr('fill', c.fill).attr('stroke', c.stroke);
    });

    beads.classed('in-custom', d => !!paint(d.r).custom);

    markMutations(beads);

    const textColor = d => {
      const c = paint(d.r);
      return c.whiteText && (c.custom || !isMissing(d)) ? '#fff' : null;
    };
    // Split beads (overlay, amino acids differ): A's letter left, B's right.
    const split = d => overlay && !manyRecs && d.rs[1] && d.rs[1].aa !== d.r.aa && state.label === 'aa';
    beads.filter(d => !split(d)).append('text')
      .text(d => (d.minor ? '' : manyRecs && slotOf(d) ? sharedLabel(d.rs) : labelFor(d.r)))
      .attr('style', d => (textColor(d) ? `fill:${textColor(d)}` : null));
    const halves = beads.filter(split);
    halves.append('line').attr('class', 'split').attr('y1', -R + 1.5).attr('y2', R - 1.5);
    halves.append('text').attr('class', 'half').attr('x', -4.8).attr('fill', colors[0]).text(d => d.r.aa);
    halves.append('text').attr('class', 'half').attr('x', 4.8).attr('fill', colors[1]).text(d => d.rs[1].aa);

    beads.each(function (d) { ring(this, d.rs, radius(d)); });

    // Mark the x50 reference residue of each helix with its generic number.
    // It goes inside the helix, where the other beads are higher or lower. Helix 8 lies flat: its label goes above or below.
    items.filter(d => /^[1-8]x50$/.test(d.r.generic)).forEach(d => {
      const label = svg.append('text').attr('class', 'x50-label').text(d.r.generic);
      if (d.r.segment === 'H8') {
        const y8 = d3.mean(own.filter(b => b.r.segment === 'H8'), b => b.y);
        label.attr('x', d.x).attr('y', d.y < y8 ? d.y - R - 4 : d.y + R + 11).attr('text-anchor', 'middle');
        return;
      }
      let side = d.x < template.helices[d.r.generic[0]].X ? 1 : -1;
      const taken = own.some(b => Math.abs(b.y - d.y) < R + 5 && (b.x - d.x) * side > 0 && (b.x - d.x) * side < 2 * R + 26);
      if (taken) side = -side;   // the extra residue of a bulge is there
      label.attr('x', d.x + side * (R + 3)).attr('y', d.y + 3).attr('text-anchor', side > 0 ? 'start' : 'end');
    });

    beads
      .on('mouseenter', function (event, d) {
        d3.select(this).classed('hover', true);
        onHover(d.rs, event);
      })
      .on('mousemove', (event, d) => onHover(d.rs, event))
      .on('mouseleave', function () { d3.select(this).classed('hover', false); onHover(null); })
      .on('click', (event, d) => onClick(d.rs, event));

    drawBoxes(parts);
    markSelected();
    if (focus) svg.selectAll('[data-focus]').filter(function () { return this.dataset.focus === focus; }).node()?.focus();
  }

  // Small dots keep their line width; the other beads of an opened part are scaled as a whole.
  const radius = d => (d.minor ? R * d.s : R);
  const place = d => `translate(${d.x},${d.y})${d.minor || d.s === 1 ? '' : ` scale(${d.s})`}`;

  // --- loops and termini --------------------------------------------------
  // Their lines and shapes, drawn under the beads.
  function drawParts(parts, line) {
    const layer = svg.append('g');
    const domains = parts.filter(p => p.open).flatMap(p => p.blocks.flatMap(b => b.domains));
    drawDomains(layer, domains);
    parts.forEach(part => {
      if (!part.open) { layer.append('path').attr('class', 'chain').attr('d', part.joins.join('')); return; }
      part.blocks.forEach(b => layer.append('path').attr('class', 'chain loop-chain')
        .style('stroke', overlay ? groupColors[b.k] : null).attr('d', b.joins.join('') + [...b.lines, ...b.links].map(points => line(points)).join('')));
    });
    const shapes = parts.filter(p => p.open).flatMap(p => p.blocks.flatMap(b => b.shapes));
    const g = layer.selectAll('g.shape').data(shapes.filter(d => d.type !== 'C' || !d.open)).join('g')
      .attr('class', d => `shape shape-${d.type}${d.open ? '' : ' symbol'}`);
    g.filter(d => d.type !== 'C').append('path').attr('class', 'shape-body').attr('d', shapePath)
      .style('stroke-width', d => (d.type === 'H' ? (d.open ? 15 : 4) * d.s : null))
      .each(function (d) {
        const mean = d3.mean(d.element.residues, r => r.plddt);
        const color = overlay ? groupColors[d.k] : !d.open && state.color === 'plddt' && mean != null ? plddtColor(mean) : null;
        if (color) d3.select(this).style(d.type === 'H' ? 'stroke' : 'fill', color).style('opacity', overlay ? 0.35 : 1);
      });

    // The symbols of a long part: click one to see its residues.
    const symbols = g.filter(d => !d.open), top = d => Math.min(d.y0, d.y1), size = d => Math.abs(d.y1 - d.y0);
    const count = symbols.filter(d => d.type === 'C' && d.element.residues.length >= 5 && !many);
    count.append('rect').attr('class', 'count').attr('rx', 6).attr('width', 24).attr('height', 13)
      .attr('transform', d => `translate(${d.px},${(d.y0 + d.y1) / 2}) scale(${d.s}) translate(-12,-6.5)`);
    count.append('text').attr('class', 'count-text').text(d => d.element.residues.length)
      .attr('transform', d => `translate(${d.px},${(d.y0 + d.y1) / 2}) scale(${d.s})`);
    symbols.append('rect').attr('class', 'hit').attr('x', d => d.px - d.half).attr('y', top).attr('width', d => 2 * d.half).attr('height', size)
      .attr('rx', 3).each(function (d) { mark(d3.select(this), d.element.residues, d.k); });
    // In a domain they open all of it.
    const loose = symbols.filter(d => !d.domain), blockOf = d => domains.find(b => b.elements.includes(d.element));
    button(loose, d => `element ${d.element.id}`, d => `${NAMES[d.type]}, ${span(d.element.residues)}. Click to show the residues`,
      d => onElement(...(d.element.all || [d.element]).map(e => e.id)));
    symbols.filter(d => d.domain).on('click', (event, d) => { onDomainHover(null); onDomain(blockOf(d).elements, true); })
      .on('mouseenter mousemove', (event, d) => onDomainHover(d.domain, event)).on('mouseleave', () => onDomainHover(null));

    // And a small "–" next to one that is open.
    const seen = new Set();
    const back = layer.selectAll(null).data(shapes.filter(d => d.long && d.open && !d.domain && !seen.has(d.element) && seen.add(d.element))).join('g')
      .attr('class', 'fold-back').attr('transform', d => `translate(${d.px - d.half - 1},${(d.y0 + d.y1) / 2}) scale(${Math.max(d.s, 0.7)})`);
    back.append('circle').attr('r', 6);
    back.append('path').attr('d', 'M-3,0H3');
    button(back, d => `element ${d.element.id}`, d => `Hide the residues of this ${NAMES[d.type].toLowerCase()}, ${span(d.element.residues)}`, d => onElement(d.element.id));
  }

  // Folded domains: a pale block under the shapes, with a strip for the name on the side away from the membrane.
  function drawDomains(layer, domains) {
    const top = d => Math.min(d.y0, d.y1), strip = d => (d.side < 0 ? top(d) : Math.max(d.y0, d.y1) - d.strip);
    const g = layer.selectAll('g.domain').data(domains).join('g')
      .attr('class', d => `domain${state.lit.has(d.domain.id) ? ' lit' : ''}`).style('--domain', d => d.domain.color);
    [13, 30, 45, 50].forEach(p => g.style(`--domain-${p}`, d => d3.interpolateRgb('#ffffff', d.domain.color)(p / 100)));
    const hover = sel => sel.on('mouseenter mousemove', (event, d) => onDomainHover(d.domain, event)).on('mouseleave', () => onDomainHover(null));
    const body = g.append('rect').attr('class', 'domain-block').attr('rx', d => 8 * d.s)
      .attr('x', d => d.x - d.half).attr('y', top).attr('width', d => 2 * d.half).attr('height', d => Math.abs(d.y1 - d.y0));
    const toggles = body.filter(d => d.long && !d.open).classed('closed', true);
    button(toggles, d => `domain ${d.domain.id} ${d.piece}`, d => `${d.domain.name}, ${span(allResidues(d))}. Click to show the residues`, d => onDomain(d.elements, true));
    hover(body);
    body.select('title').remove();   // the page's own tooltip says it
    const name = g.append('g').attr('class', 'domain-name').attr('transform', d => `translate(${d.x - d.half},${strip(d)})`);
    name.append('rect').attr('rx', 7).attr('width', d => 2 * d.half).attr('height', d => d.strip);
    name.append('text').style('font-size', d => `${0.61 * d.strip}px`).attr('x', d => d.half).attr('y', d => d.strip / 2).text(d => d.label);
    button(name, d => `domain name ${d.domain.id} ${d.piece}`, d => `${d.domain.name}: ${state.lit.has(d.domain.id) ? 'remove the highlight' : 'highlight'} in 3D`, d => onDomainName(d.domain));
    hover(name);
    name.select('title').remove();
    name.attr('aria-pressed', d => String(state.lit.has(d.domain.id)));
    const fold = g.filter(d => d.long && d.open).append('g').attr('class', 'fold-back')
      .attr('transform', d => `translate(${d.x + d.half - 10 * d.s},${strip(d) + d.strip / 2}) scale(${d.s})`);
    fold.append('circle').attr('r', 6);
    fold.append('path').attr('d', 'M-3,0H3');
    button(fold, d => `domain ${d.domain.id} ${d.piece}`, d => `Hide the residues of ${d.domain.label}`, d => onDomain(d.elements, false));
  }

  // The boxes with the names, on top of everything. A closed one opens its part; an open one, with a "–", closes it.
  function drawBoxes(parts) {
    const g = svg.append('g').selectAll('g.part-box').data(parts).join('g')
      .attr('class', d => `part-box${d.open ? ' open' : ''}`).attr('transform', d => `translate(${d.x},${d.y})`);
    const width = d => boxWidth(d.name, d.open);
    g.append('rect').attr('x', d => -width(d) / 2).attr('y', -11).attr('width', width).attr('height', 22).attr('rx', 5);
    g.append('text').attr('x', d => (d.open ? -7 : 0)).text(d => d.name);
    const minus = g.filter(d => d.open).append('g').attr('class', 'minus').attr('transform', d => `translate(${width(d) / 2 - 12},0)`);
    minus.append('circle').attr('r', 6.5);
    minus.append('path').attr('d', 'M-3,0H3');
    g.filter(d => !d.open).each(function (d) {
      const box = d3.select(this), rs = d.members.map(m => m.part.residues);
      d.members.forEach((m, i) => mark(box.select('rect'), rs[i], m.k));
      box.classed('missing', d.members.every((m, i) => rs[i].every(r => only(r, m.k).some(x => x?.missing))));
      if (d.members.some((m, i) => rs[i].some(r => only(r, m.k).some(x => x?.mutation)))) box.append('path').attr('class', 'mutation-mark')
        .attr('d', 'M0-3.4L3.4 0L0 3.4L-3.4 0Z').attr('transform', `translate(${width(d) / 2 - 1},-10)`);
    });
    const lengths = d => d.members.map(m => `${entries.length > 1 ? `${all[groupOf.indexOf(m.k)].gene} ` : ''}${span(m.part.residues)}`).join('; ');
    button(g, d => `part ${d.name}`, d => (d.open ? `Close ${d.name}` : `${d.name}: ${lengths(d)}. Click to open`), d => onPart(d.name));
  }

  // Outline a closed box or symbol that hides something marked: the selected residue, a highlight or a motif.
  // (A later call for the same box can only add a mark.)
  function mark(sel, residues, g) {
    const rec = all[groupOf.indexOf(g)];
    const group = [...state.custom].reverse().find(c => residues.some(r => c.seqs.get(rec.key)?.has(r.seq)));
    const motif = state.motifs.find(m => members(g).some(x => residues.some(r => inMotif(m, x, r))));
    const color = group?.color || motif?.color;
    if (color) sel.classed('marked', true).style('stroke', color);
    sel.each(function () { (this.hides ??= []).push({ g, seqs: new Set(residues.map(r => r.seq)) }); });
  }

  // Make SVG elements work as buttons, also with the keyboard.
  function button(sel, id, title, action) {
    sel.attr('tabindex', 0).attr('role', 'button').attr('data-focus', id).attr('aria-label', title)
      .on('click', (event, d) => { onHover(null); action(d); })
      .on('keydown', (event, d) => { if (event.key === 'Enter' || event.key === ' ') { event.preventDefault(); action(d); } });
    sel.append('title').text(title);
  }

  // Disulfide bonds, when their button is on. In a closed box the line ends at the box. Inside a symbol the
  // cysteine's place is worked out from its position in the element.
  function drawDisulfides(layouts, parts) {
    const layer = svg.append('g'), drawn = new Set();
    layouts.forEach((layout, g) => {
      const spot = new Map(layout.helix.map(d => [d.r.seq, { x: d.x, y: d.y }]));
      layout.loops.forEach(d => spot.set(d.r.seq, { x: d.x, y: d.y }));
      parts.filter(p => p.open).flatMap(p => p.blocks).filter(b => b.k === g).flatMap(b => b.shapes).filter(d => !d.open).forEach(d => {
        const rs = d.backwards ? [...d.element.residues].reverse() : d.element.residues;
        rs.forEach((r, i) => { spot.set(r.seq, { x: d.px, y: d.y0 + (d.y1 - d.y0) * (i + 0.5) / rs.length }); });
      });
      parts.filter(p => !p.open).forEach(p => p.members.filter(m => m.k === g).forEach(m => m.part.residues.forEach(r => spot.set(r.seq, p))));
      members(g).flatMap(rec => rec.disulfides || []).filter(([a, b]) => spot.get(a) !== spot.get(b)).forEach(([a, b]) => {
        const p = spot.get(a), q = spot.get(b), length = Math.hypot(q.x - p.x, q.y - p.y) || 1;
        const bend = Math.max(0.12, (many ? 6 : 18) / length);   // a slight curve, so that it is not taken for the chain
        const path = `M${p.x},${p.y}Q${(p.x + q.x) / 2 - (q.y - p.y) * bend},${(p.y + q.y) / 2 + (q.x - p.x) * bend} ${q.x},${q.y}`;
        if (drawn.has(path)) return;   // the same bond in several GPCRs
        drawn.add(path);
        layer.append('path').attr('class', 'disulfide').style('stroke-width', many ? 1.2 : null).attr('d', path)
          .append('title').text(`Disulfide bond C${a}–C${b}`);
      });
    });
  }

  // Is this residue absent from an uploaded structure on screen?
  const isMissing = d => d.rs.some(r => r?.missing);

  // A small diamond on residues that differ from the human sequence.
  function markMutations(sel) {
    sel.filter(d => d.rs.some(r => r?.mutation)).append('path').attr('class', 'mutation-mark')
      .attr('d', 'M0-3.4L3.4 0L0 3.4L-3.4 0Z').attr('transform', d => (d.minor ? 'translate(4,-4)' : `translate(${R * 0.75},${-R * 0.75})`));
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
  // (a residue in two motifs, like N7x49, gets two rings). Dashed if it is not the usual one of the motif.
  function ring(node, rs, radius) {
    const hits = state.motifs.filter(m => rs.some((r, i) => r && inMotif(m, all[i], r)));
    hits.forEach((m, i) => d3.select(node).insert('circle', ':first-child')
      .attr('class', `motif-ring${rs.some(r => r && inMotif(m, receptor, r) && unlikeMotif(m, r)) ? ' unlike' : ''}`).attr('r', radius + 3 + i * 2.6).attr('stroke', m.color));
    if (hits.length) d3.select(node).classed('in-motif', true);
  }

  // The label if every receptor has the same one here, else nothing.
  function sharedLabel(rs) {
    const labels = rs.map(r => (r ? labelFor(r) : null));
    return labels.every(l => l != null && l === labels[0]) ? labels[0] : '';
  }

  function markSelected() {
    const isSelected = rs => state.selected.some(seqs => rs.some((r, k) => r && r.seq === seqs[k]));
    svg.selectAll('g.bead, g.ghost').classed('selected', d => isSelected(d.rs)).filter('.selected').raise();
    svg.selectAll('.part-box rect, .shape .hit').classed('has-selected', function () {
      return (this.hides || []).some(({ g, seqs }) => state.selected.some(list => list.some((seq, k) => groupOf[k] === g && seqs.has(seq))));
    });
  }

  render();
  return {
    // key: lit, color, label, motifs, custom, opened or frame
    set(key, value) { state[key] = value; render(); },
    // list: the selected residues. Each is a list of residue numbers: the one in the receptor
    // and, in an overlay, the one in each partner.
    select(list) { state.selected = list; markSelected(); },
    // The box this plot needs without a frame.
    extent: () => bounds(buildItems().points, half),
  };
}

const NAMES = { H: 'Helix', E: 'Strand', C: 'Flexible part' };
const allResidues = d => d.elements.flatMap(e => e.residues).sort((a, b) => a.seq - b.seq);
const span = residues => `residues ${residues[0].seq}–${residues[residues.length - 1].seq}`;

// The box (in template px) that these points of a layout need, grown to cover `frame` if given.
export function bounds(points, half, frame = null) {
  const xs = points.map(d => d.x), ys = points.map(d => d.y);
  const b = {
    x0: Math.min(...xs) - PAD - 16, x1: Math.max(...xs) + PAD,
    y0: Math.min(...ys, -half) - PAD - 26, y1: Math.max(...ys, half) + PAD,
  };
  if (frame) {
    b.x0 = Math.min(b.x0, frame.x0); b.x1 = Math.max(b.x1, frame.x1);
    b.y0 = Math.min(b.y0, frame.y0); b.y1 = Math.max(b.y1, frame.y1);
  }
  return b;
}
