// The shape of an opened loop or terminus: helices as coils, strands as arrows, the rest as a loose line.
//
// A part of the chain is cut into elements (elementsOf), and foldPart arranges them in columns that
// go up and down in turn, like the helices of the plot itself. Two strands joined by a short turn
// so end up next to each other, as in a real sheet.
//
// Each element is drawn with one bead per residue, or, in a long part, first as a small symbol
// that opens when clicked.
//
// If a terminus has folded domains (domains.js), each one is folded on its own into a block, and
// foldRegions puts the blocks next to each other in rows, with the linkers as lines between them.

const LONG = 60;                 // a part with more residues than this opens as an outline of symbols...
const LONG_FLEXIBLE = 150;       // ...unless all of it is flexible, where an outline shows little
export const isLong = elements => d3.sum(elements, e => e.residues.length) > (elements.length > 1 ? LONG : LONG_FLEXIBLE);
const SURE = 70;                 // mean pLDDT below which AlphaFold's helix or strand is drawn as flexible
const MIN = { H: 4, E: 2 };      // shorter ones are drawn as flexible too
export const BEAD = 12;          // radius of a residue's circle (px). The template has room for this size: see BEAD in build_template.py
const STEP = { H: 25.2, E: 26, C: 25.2 };      // px along a column for each residue: neighbours just touch
export const WIDTH = { H: 68, E: 44, C: 34 };  // px across
const SMALL = { H: n => Math.max(18, n * 4.5), E: n => Math.max(22, n * 6), C: n => Math.min(60, Math.max(10, n * 3)) };   // symbols
const SMALL_WIDTH = { H: 26, E: 26, C: 28 };
const GAP = 5;                   // px between columns
const TALL = 270;                // px; start another column rather than get taller than this...
const TALL_OPEN = 380;           // ...or this, if it shows residues
const TURN = 100 * Math.PI / 180;   // an alpha helix turns 100 degrees per residue
const HAIRPIN = 6;               // two strands with at most this many residues between them

// The elements of a part: [{ type: 'H' | 'E' | 'C', id, residues }] in sequence order.
// rec.ss has one letter for each residue of the receptor.
export function elementsOf(rec, residues) {
  const runs = [];
  residues.forEach(r => {
    const type = rec.ss?.[r.seq - 1] ?? '-', last = runs[runs.length - 1];
    if (last && last.type === type && sameRegion(last.residues[0], r)) last.residues.push(r); else runs.push({ type, residues: [r] });
  });
  const out = [];
  runs.forEach(run => {
    const scores = run.residues.map(r => r.plddt).filter(v => v != null);
    const sure = !scores.length || d3.mean(scores) >= SURE;   // uploaded structures have no pLDDT
    const type = run.residues.length >= MIN[run.type] && sure ? run.type : 'C', last = out[out.length - 1];
    if (type === 'C' && last?.type === 'C' && sameRegion(last.residues[0], run.residues[0])) last.residues.push(...run.residues); else out.push({ type, residues: run.residues });
  });
  return out.map(e => ({ ...e, id: `${rec.key ?? rec.entry_name}/${e.residues[0].seq}` }));
}

const sameRegion = (a, b) => a.domain === b.domain && a.piece === b.piece;

// Arrange a part. elements: in order from where the drawing starts. ends: 2 if both ends are
// joined to a helix (then the last column has to come back), 1 for a terminus.
// backwards: the elements and residues run from the C-terminal end to the N-terminal one.
// isOpen(element): draw its residues? maxWidth: px.
//
// Positions are {x, v}: x from the left of the first column, v away from the membrane, from 0.
// Returns { width, height, beads: [{r, x, v}], shapes, line: [[{x, v}]] }. A shape is one element, or the
// piece of it in one column: { type, element, open, first, x, v0, v1 }, with first the place of its first
// residue in the element and v0 and v1 where it starts and ends. line: the chain, in pieces with
// gaps where a symbol takes its place.
export function foldPart(elements, { ends, backwards, isOpen, maxWidth }) {
  // Units that cannot be split: a residue, or a whole symbol.
  const units = elements.flatMap(e => {
    const residues = backwards ? [...e.residues].reverse() : e.residues;
    return isOpen(e) ? residues.map((r, i) => ({ e, r, i, open: true, h: STEP[e.type], w: WIDTH[e.type] }))
      : [{ e, h: SMALL[e.type](residues.length), w: SMALL_WIDTH[e.type] }];
  });
  const columns = split(units, elements, ends, maxWidth);

  const heights = columns.map(({ units }) => d3.sum(units, u => u.h));

  const beads = [], shapes = [], line = [[]];
  let x = 0, v = 0;
  columns.forEach(({ units: column, hairpin }, c) => {
    const dir = c % 2 ? -1 : 1, w = Math.max(...column.map(u => u.w));
    if (c) x += GAP;
    // A column down starts where the one up ended. The next one up starts so that the lower of those
    // two ends at 0. Between two strands a small difference stays, so that they are level with each other.
    if (dir > 0) {
      const start = Math.max(0, (heights[c + 1] || 0) - heights[c]);
      if (!hairpin || Math.abs(v - start) > 40) v = start;
    }
    const mid = x + w / 2;
    let shape = null;
    column.forEach(u => {
      const start = v, centre = v + dir * u.h / 2, type = u.e.type;
      v += dir * u.h;
      if (!shape || shape.element !== u.e) {
        shape = { type, element: u.e, open: !!u.open, x: mid, v0: start, first: u.i ?? 0 };
        shapes.push(shape);
      }
      shape.v1 = v;
      if (u.open) {
        const shift = type === 'H' ? coil(u.i) * COIL : type === 'E' ? 0 : 4 * Math.sin(centre / 17);
        beads.push({ r: u.r, x: mid + shift, v: centre });
        line[line.length - 1].push({ x: mid + shift, v: centre });
      } else if (type === 'C') {
        const n = Math.max(6, Math.round(u.h / 3));
        for (let k = 0; k <= n; k++) line[line.length - 1].push({ x: mid + 5 * Math.sin(k / n * Math.PI * Math.max(2, Math.round(u.h / 11))), v: start + dir * u.h * k / n });
      } else {   // the symbol itself continues the line
        line[line.length - 1].push({ x: mid, v: start });
        line.push([{ x: mid, v }]);
      }
    });
    x += w;
  });
  const low = Math.min(...shapes.flatMap(s => [s.v0, s.v1]));
  [...beads, ...line.flat()].forEach(p => { p.v -= low; });
  shapes.forEach(s => { s.v0 -= low; s.v1 -= low; });
  return { width: x, height: Math.max(...shapes.flatMap(s => [s.v0, s.v1])), beads, shapes, line };
}

// The same for a part with folded domains: elements are cut into regions, a domain (or a piece of one) or a linker.
// They follow each other in rows, the first to the right, the next back to the left, and so on.
// Adds to the result: blocks [{ domain, piece, elements, x, half, v0, v1 }], one for each domain, and links, the
// lines that join the regions. Its shapes have turn: -1 if drawn backwards.
// big: how much larger to write the names, for plots that are drawn small.
export function foldRegions(elements, { backwards, isOpen, big = 1 }) {
  const strip = LABEL * big;
  const regions = [];
  elements.forEach(e => {
    const { domain = null, piece } = e.residues[0], last = regions[regions.length - 1];
    if (last && last.domain === domain && last.piece === piece) last.elements.push(e); else regions.push({ domain, piece, elements: [e] });
  });
  const rows = [];
  regions.forEach(region => {
    const { domain, elements: own } = region;
    region.fold = domain || own.some(isOpen) ? foldPart(own, { ends: 2, backwards, isOpen, maxWidth: ROW }) : foldLinker(own);
    region.width = domain ? Math.max(region.fold.width + 2 * PAD, blockLabel(region).length * 6.6 * big + 40) : region.fold.width + 2 * GAP;
    const row = rows[rows.length - 1];
    if (row && row.width + region.width <= ROW) { row.regions.push(region); row.width += region.width; } else rows.push({ regions: [region], width: region.width });
  });

  const out = { beads: [], shapes: [], line: [], blocks: [], links: [] };
  let x = 0, v = 0, last = null;
  rows.forEach((row, n) => {
    const turn = n % 2 ? -1 : 1, height = Math.max(...row.regions.map(r => r.fold.height));
    if (turn < 0) x = Math.max(x, row.width);
    row.regions.forEach((region, i) => {
      const { fold, domain, width } = region, left = turn > 0 ? x : x - width;
      const inner = (width - fold.width) / 2, base = v + (domain ? PAD : 0);
      const px = p => (turn > 0 ? left + inner + p : left + width - inner - p), move = p => ({ ...p, x: px(p.x), v: base + p.v });
      out.beads.push(...fold.beads.map(move));
      const line = fold.line.map(points => points.map(move));
      out.line.push(...line);
      out.shapes.push(...fold.shapes.map(s => ({ ...s, x: px(s.x), v0: base + s.v0, v1: base + s.v1, turn, domain })));
      const start = line[0][0], end = line.at(-1).at(-1);
      if (last) {
        const side = turn > 0 ? left - 8 : left + width + 8;   // between two rows the line goes around the block
        out.links.push(i ? [last, start] : [last, { x: side, v: last.v }, { x: side, v: start.v }, start]);
      }
      last = end;
      if (domain) out.blocks.push({ domain, piece: region.piece, elements: region.elements, label: blockLabel(region),
        x: left + width / 2, half: width / 2 - 2, v0: v, v1: v + fold.height + 2 * PAD + strip, strip });
      x += turn * width;
    });
    v += height + 2 * PAD + strip + ROW_GAP;
  });
  // A row that is wider than the ones before it starts further out: move everything to begin at 0.
  const low = Math.min(...out.blocks.map(b => b.x - b.half), ...out.shapes.map(s => s.x), 0);
  [...out.beads, ...out.shapes, ...out.blocks, ...out.line.flat()].forEach(p => { p.x -= low; });
  out.links = out.links.map(points => points.map(p => (out.line.some(l => l.includes(p)) ? p : { ...p, x: p.x - low })));
  return { ...out, height: v - ROW_GAP, width: Math.max(...out.blocks.map(b => b.x + b.half), ...out.shapes.map(s => s.x + (s.half || 14)), ...out.links.flat().map(p => p.x)) };
}
const ROW = 600;       // px; start another row rather than get wider than this
const PAD = 12;        // px between the edge of a block and what is in it
const LABEL = 18;   // height of the strip with a block's name
const ROW_GAP = 16;
const blockLabel = ({ domain, piece }) => domain.label + (domain.segments.length > 1 ? ` (${piece + 1}/${domain.segments.length})` : '');

// A linker as one wavy line across, a symbol like the others.
function foldLinker(elements) {
  const width = Math.max(24, d3.sum(elements, e => SMALL.C(e.residues.length))), height = 24, n = Math.round(width / 3);
  const line = d3.range(n + 1).map(k => ({ x: width * k / n, v: height / 2 + 4 * Math.sin(k / n * Math.PI * Math.max(2, Math.round(width / 11))) }));
  return { width, height, beads: [], line: [line],
    shapes: [{ type: 'C', element: elements.length > 1 ? { ...elements[0], residues: elements.flatMap(e => e.residues), all: elements } : elements[0],
      open: false, first: 0, x: width / 2, half: width / 2, v0: 0, v1: height }] };
}
const COIL = 21;       // radius of a coil drawn with residues
const coil = i => Math.cos(i * TURN);

// Cut the units into columns of about the same height, without cutting through a helix or strand,
// and with the turn between two strands at the end of a column. Returns [{ units, hairpin }], where
// hairpin says that the column starts in such a turn. Finds the best cuts for every
// number of columns at once (dynamic programming), then takes the smallest number that is not too tall.
function split(units, elements, ends, maxWidth) {
  const n = units.length, total = d3.sum(units, u => u.h);
  // Longer parts may be taller, so that they do not get too wide.
  const tall = Math.max(units.some(u => u.open) ? TALL_OPEN : TALL, Math.sqrt(total * 45), 1.25 * total / Math.max(1, Math.floor(maxWidth / (WIDTH.C + GAP))));
  const at = [0];
  units.forEach((u, i) => at.push(at[i] + u.h));

  // Cost of a cut just before unit i.
  const cutCost = Array(n + 1).fill(0), index = new Map(elements.map((e, i) => [e, i]));
  for (let i = 1; i < n; i++) {
    const a = units[i - 1], b = units[i];
    if (a.e === b.e && a.e.type !== 'C') { cutCost[i] = 100; continue; }
    const k = index.get(a.e.type === 'C' ? a.e : b.e);   // the turn this cut is in, if it is one
    const turn = elements[k], size = turn.residues.length;
    if (turn.type !== 'C' || size > HAIRPIN || elements[k - 1]?.type !== 'E' || elements[k + 1]?.type !== 'E') continue;
    const before = a.e === turn ? (a.open ? a.i + 1 : size) : 0;
    cutCost[i] = -0.8 + 0.3 * Math.abs(before - size / 2);
  }

  const most = Math.min(n, Math.ceil(total / tall) * 2 + 4);
  const best = [Array(n + 1).fill(Infinity)], from = [[]];
  best[0][0] = 0;
  for (let c = 1; c <= most; c++) {
    best.push(Array(n + 1).fill(Infinity)); from.push([]);
    for (let end = c; end <= n; end++) for (let start = end - 1; start >= c - 1; start--) {
      const h = (at[end] - at[start]) / tall;
      if (h > 2 && start < end - 1 && c > 1 && cutCost[start] < 100) break;
      const onlyTurn = cutCost[start] < 0 && cutCost[end] < 0 && units[start].e === units[end - 1].e;   // no column for a turn alone
      const cost = best[c - 1][start] + h * h + (start ? cutCost[start] : 0) + (onlyTurn ? 2 : 0);
      if (cost < best[c][end]) { best[c][end] = cost; from[c][end] = start; }
    }
  }
  const columnsFor = c => {
    const out = [];
    for (let end = n; c > 0; c--) { const start = from[c][end]; out.unshift({ units: units.slice(start, end), hairpin: cutCost[start] < 0 }); end = start; }
    return out;
  };
  let choice = null;
  for (let c = ends === 2 && n > 1 ? 2 : 1; c <= most; c += ends) {
    if (best[c][n] === Infinity) continue;
    const columns = columnsFor(c);
    const width = d3.sum(columns, col => Math.max(...col.units.map(u => u.w))) + GAP * (c - 1);
    if (choice && width > maxWidth) break;
    choice = columns;
    if (Math.max(...columns.map(col => d3.sum(col.units, u => u.h))) <= tall) break;
  }
  return choice;
}

// ------------------------------------------------------------ drawing the shapes
// The outline of a shape as an SVG path. layout.js has added to it: px, its x in the plot;
// py(v), which turns v into the plot's y; s, its scale; flip, -1 if it is drawn from right to left.
export function shapePath(shape) {
  const { type, open, v0, v1, px: x, py: y, s } = shape, dir = Math.sign(v1 - v0);
  if (type === 'H') {
    const n = Math.abs(v1 - v0) / (open ? STEP.H : 4.5), width = open ? COIL : 7, points = [];
    for (let t = -0.5; t <= n - 0.5 + 1e-6; t += 0.125) {
      points.push(`${(x + shape.flip * width * s * coil(t + shape.first)).toFixed(1)},${y(v0 + dir * (t + 0.5) * Math.abs(v1 - v0) / n).toFixed(1)}`);
    }
    return `M${points.join('L')}`;
  }
  // An arrow that points along the chain, from the N-terminal to the C-terminal end.
  const [a, b] = shape.backwards ? [v1, v0] : [v0, v1], d = Math.sign(b - a);
  const body = (open ? 14.5 : 5) * s, head = (open ? 22 : 10) * s, neck = b - d * Math.min(open ? 33 : 10, Math.abs(b - a) * 0.6);
  return `M${x - body},${y(a)}L${x - body},${y(neck)}L${x - head},${y(neck)}L${x},${y(b)}L${x + head},${y(neck)}L${x + body},${y(neck)}L${x + body},${y(a)}Z`;
}
