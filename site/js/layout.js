// Work out where everything in the snake plot goes.
//
// Helix residues (TM1-7, H8) go straight into their fixed template slot, looked up by generic
// number. That is what makes plots comparable across receptors. Loops and termini ("parts") have
// no fixed slots. Each is a small box with its name until it is opened, and then a drawing of its
// shape (loops.js). Every part has its own strip of the plot, above or below the helices it
// joins, so that parts can be opened together without getting in each other's way.
import { elementsOf, foldPart, foldRegions, isLong, BEAD, WIDTH } from './loops.js';

export const PARTS = ['N-term', 'ICL1', 'ECL1', 'ICL2', 'ECL2', 'ICL3', 'ECL3', 'C-term'];
const CLEAR = 40;         // px between the helices and an opened part
const LABEL_CLEAR = 48;   // and between the helices and a closed box
const BETWEEN = 12;       // px between the same part of two receptors in an overlay
const DOT_SCALE = 0.45;   // size of opened parts when 3 or 4 GPCRs are overlaid

const cache = new WeakMap();
// A receptor cut into { helix: [{r, x, y, front}], parts: Map(name -> part), plain: [part] }.
// part: { name, side, before, after, residues, elements, long, domains }, where before and after are the
// helix beads it is joined to, domains says whether a terminus has folded domains, and side is -1 outside the cell (up) or +1 inside. plain: the few
// residues that some receptors have between TM7 and helix 8. They are always drawn.
export function partsOf(rec, template) {
  if (cache.has(rec)) return cache.get(rec);
  const helix = [], parts = new Map(), plain = [];
  let part = null, before = null;
  rec.residues.forEach(r => {
    const s = (r.segment.startsWith('TM') || r.segment === 'H8') && template.slots[r.generic];
    if (s) {
      before = { r, x: s.x, y: s.y, front: s.front };
      helix.push(before);
      if (part) part.after = before;
      part = null;
      return;
    }
    if (!part) {
      // The N-terminus of adhesion receptors has segments of its own (A.H1, B.S1...).
      const name = before ? r.segment : 'N-term';
      part = { name, side: name.startsWith('ECL') || name === 'N-term' ? -1 : 1, before, after: null, residues: [] };
      if (PARTS.includes(name)) parts.set(name, part); else plain.push(part);
    }
    part.residues.push(r);
  });
  parts.forEach(p => { p.elements = elementsOf(rec, p.residues); p.long = isLong(p.elements);
    p.domains = (!p.before || !p.after) && p.elements.some(e => e.residues[0].domain); });
  const out = { helix, parts, plain };
  cache.set(rec, out);
  return out;
}

// Which part and element hold residue number `seq`? Null for a helix residue.
export function whereIs(rec, template, seq) {
  for (const part of partsOf(rec, template).parts.values()) {
    const element = part.elements.find(e => e.residues.some(r => r.seq === seq));
    if (element) return { part, element };
  }
  return null;
}

// Lay out one plot. recs: the receptor, and in an overlay the others (one for each GPCR).
// opened: { parts: Set of names, elements: Set of element ids (for the outlines of long parts) }.
//
// Returns { layouts: [{ helix, loops }] with the beads of each receptor, parts: [...], points },
// where points covers everything drawn. A bead is {r, x, y, front, s}, s its scale. A part is
//   { name, open: false, x, y, joins: [path], members: [{k, part}] }   or
//   { name, open: true, x, y, blocks: [{ k, part, shapes, lines, joins, domains, links, s }] }
// with x, y the centre of its box, and k the receptor's place in recs.
export function layoutPlot(recs, template, opened) {
  const all = recs.map(rec => partsOf(rec, template));
  const layouts = all.map(p => ({ helix: p.helix.map(b => ({ ...b, s: 1 })),
    loops: p.plain.flatMap(part => between(part, p.helix)) }));
  const beads = layouts.flatMap(l => [...l.helix, ...l.loops]);
  const X = i => template.helices[i].X;
  const pitch = X(2) - X(1);
  const many = recs.length > 2;

  const isOpen = part => e => !part.long || opened.elements.has(e.id);   // draw its residues?

  const parts = [];
  for (const name of PARTS) {
    const members = all.map((p, k) => ({ k, part: p.parts.get(name) })).filter(m => m.part);
    if (!members.length) continue;
    const { side, before, after } = members[0].part;
    // The outermost helix bead between x = a and x = b.
    const edge = (a, b) => side * Math.max(...beads.filter(d => d.x >= a - BEAD && d.x <= b + BEAD).map(d => side * d.y),
      ...members.flatMap(m => [m.part.before, m.part.after]).filter(Boolean).map(d => side * d.y));
    const isLoop = !!(before && after);
    const centre = isLoop ? (Math.round(before.x / pitch) + Math.round(after.x / pitch)) / 2 * pitch : null;

    if (!opened.parts.has(name)) {
      const w = boxWidth(name) / 2;
      const x = isLoop ? centre : name === 'N-term' ? after.x - 52
        : before.r.segment === 'H8' ? before.x - 30 : X(7) + 52;   // without helix 8, to the right of TM7: TM6 is on the left
      const y = edge(isLoop ? before.x : x, isLoop ? after.x : x) + side * (isLoop ? LABEL_CLEAR : 48);
      const join = (from, at) => `M${from.x},${from.y}C${from.x},${from.y + side * Math.abs(y - from.y) * 0.75} ${at + Math.sign(at - x) * 12},${y} ${at},${y}`;
      parts.push({ name, open: false, x, y, members, joins: [
        ...(before ? [join(before, isLoop || x > before.x ? x - w : x + w)] : []), ...(after ? [join(after, x + w)] : [])] });
      continue;
    }

    // Opened: fold each receptor's part, then put them next to each other.
    const room = isLoop ? pitch * 1.9 : Infinity;
    const folds = members.map(({ k, part }) => {
      const backwards = name === 'N-term';   // drawn from TM1 outwards
      const inOrder = backwards ? [...part.elements].reverse() : part.elements;
      const fold = part.domains ? foldRegions(inOrder, { backwards, isOpen: isOpen(part), big: many ? 0.8 / DOT_SCALE : 1 }) : foldPart(inOrder, { ends: isLoop ? 2 : 1, backwards, isOpen: isOpen(part), maxWidth: isLoop ? room / (many ? DOT_SCALE * members.length : members.length) : Infinity });
      fold.shapes.forEach(s => { s.backwards = backwards; });
      return { k, part, fold };
    });
    const width = d3.sum(folds, f => f.fold.width) || 1, gaps = BETWEEN * (folds.length - 1);
    const s = Math.min(many ? DOT_SCALE : 1, isLoop ? Math.max(0.35, (room - gaps) / width) : 1);
    const full = width * s + gaps;
    // Loops are centred on their two helices. The N-terminus grows to the left from TM1, and the
    // C-terminus to the left below helix 8 as far as there is room, otherwise to the right.
    let x0 = isLoop ? centre - full / 2 : name === 'N-term' ? after.x + 24 : Math.max(before.x + 24, X(6) + 60 + full);
    const mirror = !isLoop;
    const base = edge(mirror ? x0 - full : x0, mirror ? x0 : x0 + full) + side * (CLEAR + (isLoop ? 0 : 8 * (folds.length - 1)));
    const right = Math.max(x0, x0 + full), left = x0;
    const blocks = folds.map(({ k, part, fold }) => {
      const start = x0;
      const px = x => (mirror ? start - x * s : start + x * s), py = v => base + side * v * s;
      x0 += (mirror ? -1 : 1) * (fold.width * s + BETWEEN);
      layouts[k].loops.push(...fold.beads.map(b => ({ r: b.r, x: px(b.x), y: py(b.v), front: true, s })));
      const lines = fold.line.map(points => points.map(p => ({ x: px(p.x), y: py(p.v) })));
      const ends = [[part.before || part.after, lines[0][0]], ...(isLoop ? [[part.after, lines.at(-1).at(-1)]] : [])];
      const joins = ends.map(([from, to]) => {
        const bend = Math.max(14, Math.abs(to.y - from.y) * 0.55);
        return `M${from.x},${from.y}C${from.x},${from.y + side * bend} ${to.x},${to.y - side * bend} ${to.x},${to.y}`;
      });
      const shapes = fold.shapes.map(shape => ({ ...shape, k, s, px: px(shape.x), y0: py(shape.v0), y1: py(shape.v1),
        half: (shape.half || (shape.open ? WIDTH[shape.type] / 2 : 14)) * s, py, flip: (mirror ? -1 : 1) * (shape.turn || 1), long: part.long }));
      const domains = (fold.blocks || []).map(b => ({ ...b, k, s, x: px(b.x), half: b.half * s, strip: b.strip * s, y0: py(b.v0), y1: py(b.v1), side, long: part.long,
        open: b.elements.some(isOpen(part)) }));
      const links = (fold.links || []).map(points => points.map(p => ({ x: px(p.x), y: py(p.v) })));
      return { k, part, shapes, lines, joins, domains, links, s };
    });
    const height = Math.max(...folds.map(f => f.fold.height)) * s;
    parts.push({ name, open: true, x: mirror ? left - full / 2 : (left + right) / 2, y: base + side * (height + 24), blocks, members,
      corners: [{ x: mirror ? left - full : left, y: base }, { x: mirror ? left : right, y: base + side * height }] });
  }

  const points = [...layouts.flatMap(l => [...l.helix, ...l.loops]),
    ...parts.flatMap(p => [{ x: p.x - boxWidth(p.name) / 2, y: p.y }, { x: p.x + boxWidth(p.name) / 2, y: p.y }, ...(p.corners || [])])];
  return { layouts, parts, points };
}

// Width of the box with a part's name, with room for the "–" when it is open.
export const boxWidth = (name, open = false) => name.length * 7 + 16 + (open ? 18 : 0);

// The residues between TM7 and helix 8 of a few receptors: spread on a curve, which bends just as
// far as it takes to keep the residues apart from each other and from the helices.
function between({ residues, before, after }, helix) {
  const a = before, b = after || { x: before.x + 40, y: before.y }, n = residues.length + 1;
  const length = Math.hypot(b.x - a.x, b.y - a.y) || 1, across = { x: -(b.y - a.y) / length, y: (b.x - a.x) / length };
  const curve = bend => residues.map((r, i) => {
    const t = (i + 1) / n, off = 4 * t * (1 - t) * bend;
    return { r, x: a.x + (b.x - a.x) * t + off * across.x, y: a.y + (b.y - a.y) * t + off * across.y, front: true, s: 1 };
  });
  const closest = beads => Math.min(...beads.flatMap((p, i) => [...helix, ...beads.slice(0, i)].map(q => Math.hypot(p.x - q.x, p.y - q.y))));
  const curves = d3.range(0, 160, 4).flatMap(bend => [curve(bend), curve(-bend)]);
  return curves.find(beads => closest(beads) >= 2 * BEAD) || d3.greatest(curves, closest);
}
