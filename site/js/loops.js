// The shape of an opened loop or terminus: helices as coils, strands as arrows, the rest as a loose line.
//
// A part of the chain is cut into elements (elementsOf), and foldPart arranges them in columns that
// go up and down in turn, like the helices of the plot itself. Two strands joined by a short turn
// so end up next to each other, as in a real sheet.
//
// Each element is drawn with one bead per residue, or, in a long part, first as a small symbol
// that opens when clicked.

const LONG = 60;                 // a part with more residues than this opens as an outline of symbols...
const LONG_FLEXIBLE = 150;       // ...unless all of it is flexible, where an outline shows little
export const isLong = elements => d3.sum(elements, e => e.residues.length) > (elements.length > 1 ? LONG : LONG_FLEXIBLE);
const SURE = 70;                 // mean pLDDT below which AlphaFold's helix or strand is drawn as flexible
const MIN = { H: 4, E: 2 };      // shorter ones are drawn as flexible too
const STEP = { H: 16, E: 19, C: 18 };          // px along a column for each residue
const WIDTH = { H: 48, E: 32, C: 27 };         // px across
const SMALL = { H: n => Math.max(18, n * 4.5), E: n => Math.max(22, n * 6), C: n => Math.min(60, Math.max(10, n * 3)) };   // symbols
const SMALL_WIDTH = { H: 26, E: 26, C: 28 };
const GAP = 5;                   // px between columns
const TALL = 270;                // px; start another column rather than get taller than this
const TURN = 100 * Math.PI / 180;   // an alpha helix turns 100 degrees per residue
const HAIRPIN = 6;               // two strands with at most this many residues between them

// The elements of a part: [{ type: 'H' | 'E' | 'C', id, residues }] in sequence order.
// rec.ss has one letter for each residue of the receptor.
export function elementsOf(rec, residues) {
  const runs = [];
  residues.forEach(r => {
    const type = rec.ss?.[r.seq - 1] ?? '-', last = runs[runs.length - 1];
    if (last && last.type === type) last.residues.push(r); else runs.push({ type, residues: [r] });
  });
  const out = [];
  runs.forEach(run => {
    const scores = run.residues.map(r => r.plddt).filter(v => v != null);
    const sure = !scores.length || d3.mean(scores) >= SURE;   // uploaded structures have no pLDDT
    const type = run.residues.length >= MIN[run.type] && sure ? run.type : 'C', last = out[out.length - 1];
    if (type === 'C' && last?.type === 'C') last.residues.push(...run.residues); else out.push({ type, residues: run.residues });
  });
  return out.map(e => ({ ...e, id: `${rec.key ?? rec.entry_name}/${e.residues[0].seq}` }));
}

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
        const shift = type === 'H' ? coil(u.i) * 15 : type === 'E' ? 0 : 4 * Math.sin(centre / 17);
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
const coil = i => Math.cos(i * TURN);

// Cut the units into columns of about the same height, without cutting through a helix or strand,
// and with the turn between two strands at the end of a column. Returns [{ units, hairpin }], where
// hairpin says that the column starts in such a turn. Finds the best cuts for every
// number of columns at once (dynamic programming), then takes the smallest number that is not too tall.
function split(units, elements, ends, maxWidth) {
  const n = units.length, total = d3.sum(units, u => u.h);
  // Longer parts may be taller, so that they do not get too wide.
  const tall = Math.max(TALL, Math.sqrt(total * 45), 1.25 * total / Math.max(1, Math.floor(maxWidth / (WIDTH.C + GAP))));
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
    const n = Math.abs(v1 - v0) / (open ? STEP.H : 4.5), width = open ? 15 : 7, points = [];
    for (let t = -0.5; t <= n - 0.5 + 1e-6; t += 0.125) {
      points.push(`${(x + shape.flip * width * s * coil(t + shape.first)).toFixed(1)},${y(v0 + dir * (t + 0.5) * Math.abs(v1 - v0) / n).toFixed(1)}`);
    }
    return `M${points.join('L')}`;
  }
  // An arrow that points along the chain, from the N-terminal to the C-terminal end.
  const [a, b] = shape.backwards ? [v1, v0] : [v0, v1], d = Math.sign(b - a);
  const body = (open ? 10.5 : 5) * s, head = (open ? 16 : 10) * s, neck = b - d * Math.min(open ? 24 : 10, Math.abs(b - a) * 0.6);
  return `M${x - body},${y(a)}L${x - body},${y(neck)}L${x - head},${y(neck)}L${x},${y(b)}L${x + head},${y(neck)}L${x + body},${y(neck)}L${x + body},${y(a)}Z`;
}
