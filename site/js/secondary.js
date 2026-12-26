// Find helices, strands and disulfide bonds in an uploaded structure.
//
// AlphaFold models come with these already (pipeline/secondary.py). Uploaded files often do not,
// so they are worked out here from the coordinates, with the rules of DSSP (Kabsch & Sander 1983),
// the method AlphaFold DB uses too: find the hydrogen bonds between backbone N-H and C=O groups,
// then read helices and strands from their pattern. Less exact structures get help from the C-alphas.
import { joined } from './structure-file.js';

const S_S_MAX = 2.5;      // Å; a disulfide bond is about 2.05 Å long
const H_BOND = -0.5;      // kcal/mol; a weaker one does not count
const FAR = 9;            // Å between C-alphas: too far apart for a hydrogen bond

const minus = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);

// residues: one chain, as read by structure-file.js. Returns { ss: ['H' | 'E' | '-', ...] for each
// residue, disulfides: [[index, index], ...] }.
export function findSecondary(residues) {
  const at = (r, name) => { const a = r.atoms.find(x => x.name === name); return a && [a.x, a.y, a.z]; };
  const n = residues.length;
  const bb = residues.map(r => ({ N: at(r, 'N'), CA: r.ca, C: at(r, 'C'), O: at(r, 'O') }));
  const linked = residues.map((r, i) => i > 0 && joined(residues[i - 1], r));   // bonded to the one before?
  // Files rarely have hydrogens. The one on N points away from the C=O of the residue before.
  bb.forEach((b, i) => {
    const p = bb[i - 1];
    if (!linked[i] || residues[i].aa === 'P' || !b.N || !p.C || !p.O) return;
    const co = minus(p.C, p.O), len = Math.hypot(...co);
    b.H = b.N.map((v, k) => v + co[k] / len);
  });

  // bond(i, j): does the C=O of residue i accept a hydrogen bond from the N-H of residue j?
  const bonds = new Set();
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    const a = bb[i], d = bb[j];
    if (i === j || j === i + 1 || !a.CA || !d.CA || !a.C || !a.O || !d.H || dist(a.CA, d.CA) > FAR) continue;
    const energy = 27.9 * (1 / dist(a.O, d.N) + 1 / dist(a.C, d.H) - 1 / dist(a.O, d.H) - 1 / dist(a.C, d.N));
    if (energy < H_BOND) bonds.add(i * n + j);
  }
  const bond = (i, j) => i >= 0 && j >= 0 && i < n && j < n && bonds.has(i * n + j);
  // No break in the chain from residue i to residue j?
  const breaks = [];
  linked.forEach((ok, i) => breaks.push((breaks[i - 1] || 0) + (ok ? 0 : 1)));
  const whole = (i, j) => i >= 0 && j < n && breaks[i] === breaks[j];

  const ss = Array(n).fill('-');
  // Helix: two bonds in a row from C=O of i to N-H of i+4 (alpha), i+3 (3-10) or i+5 (pi).
  for (const turn of [4, 3, 5]) for (let i = 1; i + turn < n; i++) {
    if (bond(i - 1, i - 1 + turn) && bond(i, i + turn) && whole(i - 1, i + turn)) for (let k = i; k < i + turn; k++) ss[k] = 'H';
  }
  // Strand: two stretches of chain side by side, bonded in one of the patterns of a sheet.
  for (let i = 1; i < n - 1; i++) for (let j = i + 3; j < n - 1; j++) {
    if (!bb[i].CA || !bb[j].CA || dist(bb[i].CA, bb[j].CA) > FAR || !whole(i - 1, i + 1) || !whole(j - 1, j + 1)) continue;
    const parallel = (bond(i - 1, j) && bond(j, i + 1)) || (bond(j - 1, i) && bond(i, j + 1));
    const anti = (bond(i, j) && bond(j, i)) || (bond(i - 1, j + 1) && bond(j - 1, i + 1));
    if (parallel || anti) [i, j].forEach(k => { if (ss[k] === '-') ss[k] = 'E'; });
  }

  addFromPath(residues, ss, whole);

  const sulphurs = residues.map((r, i) => [i, r.aa === 'C' && at(r, 'SG')]).filter(([, p]) => p);
  const disulfides = sulphurs.flatMap(([i, p], k) => sulphurs.slice(k + 1).filter(([, q]) => dist(p, q) < S_S_MAX).map(([j]) => [i, j]));
  return { ss, disulfides };
}

// In many cryo-EM structures the C=O groups are a bit turned, so that hydrogen bonds are missed. The
// path of the C-alphas is more reliable there, so what it shows clearly is added to ss.
const TRUST = 0.9;   // share of the path's helix residues that the hydrogen bonds must show to be trusted for helices
function addFromPath(residues, ss, whole) {
  const n = residues.length, ca = i => residues[i]?.ca;
  const about = (i, j, length, margin) => ca(i) && ca(j) && Math.abs(dist(ca(i), ca(j)) - length) < margin;

  // Helix: five residues with the spacing of an alpha helix.
  const helix = new Set();
  for (let i = 0; i + 4 < n; i++) {
    if (whole(i, i + 4) && [0, 1, 2].every(k => about(i + k, i + k + 2, 5.5, 0.6)) && [0, 1].every(k => about(i + k, i + k + 3, 5.2, 0.9))
      && about(i, i + 4, 6.2, 0.9)) [1, 2, 3].forEach(k => helix.add(i + k));
  }
  if ([...helix].filter(i => ss[i] === 'H').length < TRUST * helix.size) helix.forEach(i => { if (ss[i] === '-') ss[i] = 'H'; });

  // Two strands joined by a turn, as in ECL2 of many receptors: stretched pieces that run back along
  // each other for at least LADDER pairs of residues.
  const LADDER = 5;
  const pair = (i, j) => about(i, j, 5.2, 1.1) && about(i - 1, i + 1, 6.6, 0.9) && about(j - 1, j + 1, 6.6, 0.9);
  for (let i = 1; i < n; i++) for (let j = i + 3; j < Math.min(n, i + 40); j++) {
    if (pair(i + 1, j - 1) && j - i > 5) continue;   // start from the innermost pair
    let k = 0;
    while (pair(i - k, j + k) && whole(i - k, j + k)) k++;
    if (k >= LADDER) for (let m = 0; m < k; m++) [i - m, j + m].forEach(x => { if (ss[x] === '-') ss[x] = 'E'; });
  }
}
