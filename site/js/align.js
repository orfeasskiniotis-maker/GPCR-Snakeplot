// Match an uploaded structure to a GPCR and place it in the site's 3D frame.
//
//   rankReceptors   which of the 387 GPCRs does this chain look like?
//   alignChain      which residue of that GPCR is each residue of the chain?
//   fitOnto         the rotation and shift that puts it on the AlphaFold model
//
// The match uses the amino acid sequence, not the residue numbers in the file, so
// files with their own numbering work too.
import { joined } from './structure-file.js';

// ---------------------------------------------------------- which GPCR?
// Count the 5-letter words the chain shares with each GPCR. It is quick, and
// related receptors score far lower than the right one.
const WORD = 5;
const words = s => {
  const set = new Set();
  for (let i = 0; i + WORD <= s.length; i++) set.add(s.slice(i, i + WORD));
  return set;
};
export const sequenceOf = chain => chain.residues.map(r => r.aa).join('');

// sequences: {entry name: sequence}. Returns [{entry, shared}], best first.
export function rankReceptors(chain, sequences) {
  const mine = [...words(sequenceOf(chain))].filter(w => !w.includes('X'));
  return Object.entries(sequences)
    .map(([entry, seq]) => ({ entry, shared: mine.reduce((n, w) => n + seq.includes(w), 0) }))
    .filter(x => x.shared > 0).sort((a, b) => b.shared - a.shared);
}

// --------------------------------------------------- residue by residue
// Smith-Waterman local alignment with affine gaps, set up for structures:
//   - A gap costs a lot to open and almost nothing to extend, because gaps here are
//     either a loop missing from the structure or a whole fusion protein (T4 lysozyme, BRIL).
//   - Opening one is cheaper where the chain is broken in 3D, where a missing loop must be.
//   - A small bonus goes to residues whose number in the file fits the numbering of the
//     rest. It settles which side of a missing loop a residue belongs to.
const MATCH = 5, MISMATCH = -4, OPEN = 26, OPEN_AT_BREAK = 11, EXTEND = 0.02, NUMBER_BONUS = 1;

// Returns { map: [position in seq (1-based) or 0, per chain residue], aligned, identical }.
export function alignChain(chain, seq) {
  const rs = chain.residues, n = rs.length, m = seq.length;
  const offset = numberingOffset(rs, seq);
  const broken = rs.map((r, i) => i > 0 && !joined(rs[i - 1], r));
  const W = m + 1;
  // H: best score ending here. E: ending in a gap that skips GPCR residues. F: skipping chain residues.
  const H = new Float32Array((n + 1) * W), from = new Uint8Array((n + 1) * W);
  const F = new Float32Array(W).fill(-1e9);
  // Bits of `from`: 0-1 where H came from (0 stop, 1 diagonal, 2 E, 3 F); 4 E extends; 8 F extends.
  let best = 0, bi = 0, bj = 0;
  for (let i = 1; i <= n; i++) {
    const r = rs[i - 1];
    // A gap that skips GPCR residues sits after chain residue i, one that skips chain residues before it.
    const openE = i < n && broken[i] ? OPEN_AT_BREAK : OPEN, openF = broken[i - 1] ? OPEN_AT_BREAK : OPEN;
    let E = -1e9;
    for (let j = 1; j <= m; j++) {
      const k = i * W + j;
      let bits = 0;
      const eo = H[k - 1] - openE, ee = E - EXTEND;
      if (ee > eo) { E = ee; bits |= 4; } else E = eo;
      const fo = H[k - W] - openF, fe = F[j] - EXTEND;
      if (fe > fo) { F[j] = fe; bits |= 8; } else F[j] = fo;
      const same = r.aa === seq[j - 1];
      const d = H[k - W - 1] + (r.aa === 'X' ? 0 : same ? MATCH : MISMATCH) + (offset != null && r.num + offset === j ? NUMBER_BONUS : 0);
      let h = 0, src = 0;
      if (d > h) { h = d; src = 1; }
      if (E > h) { h = E; src = 2; }
      if (F[j] > h) { h = F[j]; src = 3; }
      H[k] = h; from[k] = bits | src;
      if (h > best) { best = h; bi = i; bj = j; }
    }
  }
  const map = new Array(n).fill(0);
  let i = bi, j = bj, state = 1, aligned = 0, identical = 0;
  while (i > 0 && j > 0) {
    const bits = from[i * W + j];
    if (state === 1) {
      const src = bits & 3;
      if (src === 0) break;
      if (src === 1) {
        map[i - 1] = j; aligned++;
        if (rs[i - 1].aa === seq[j - 1]) identical++;
        i--; j--;
      } else state = src;
    } else if (state === 2) { if (!(bits & 4)) state = 1; j--; }
    else { if (!(bits & 8)) state = 1; i--; }
  }
  return { map, aligned, identical };
}

// The most common difference between position in the GPCR and number in the file, or null
// if the words the two share do not agree on one.
function numberingOffset(rs, seq) {
  const votes = new Map();
  let total = 0;
  for (let i = 0; i + WORD <= rs.length; i++) {
    const p = seq.indexOf(rs.slice(i, i + WORD).map(r => r.aa).join(''));
    if (p < 0) continue;
    const off = p + 1 - rs[i].num;
    votes.set(off, (votes.get(off) || 0) + 1); total++;
  }
  const [off, count] = [...votes].sort((a, b) => b[1] - a[1])[0] || [null, 0];
  return count > total / 2 ? off : null;
}

// ------------------------------------------------------- superposition
// Least-squares fit of points `moving` onto `fixed` (same order), as the pipeline's
// superpose.py does. Pairs that end up far apart are then left out and the fit repeated: in
// an active structure TM6 has swung out, and should show as moved instead of
// pulling every other helix out of place.
// Returns { move(xyz), rmsd, used } or null with too few pairs.
export function fitOnto(moving, fixed) {
  let keep = moving.map((_, i) => i);
  if (keep.length < 20) return null;
  let move, dist;
  for (let round = 0; round < 8; round++) {
    move = leastSquares(keep.map(i => moving[i]), keep.map(i => fixed[i]));
    dist = moving.map((p, i) => Math.hypot(...move(p).map((v, k) => v - fixed[i][k])));
    const sorted = [...dist].sort((a, b) => a - b), median = sorted[sorted.length >> 1];
    const next = dist.map((d, i) => (d < Math.max(1.5, 2 * median) ? i : -1)).filter(i => i >= 0);
    if (next.length < 20 || (next.length === keep.length && next.every((v, k) => v === keep[k]))) break;
    keep = next;
  }
  return { move, used: keep.length, rmsd: Math.sqrt(keep.reduce((s, i) => s + dist[i] ** 2, 0) / keep.length) };
}

// Horn's method: the best rotation is the top eigenvector (a quaternion) of a 4x4 matrix.
function leastSquares(a, b) {
  const mean = ps => [0, 1, 2].map(k => ps.reduce((s, p) => s + p[k], 0) / ps.length);
  const ca = mean(a), cb = mean(b);
  const S = [0, 1, 2].map(r => [0, 1, 2].map(c => a.reduce((s, p, i) => s + (p[r] - ca[r]) * (b[i][c] - cb[c]), 0)));
  const [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = S;
  const [w, x, y, z] = topEigenvector([
    [xx + yy + zz, yz - zy, zx - xz, xy - yx],
    [yz - zy, xx - yy - zz, xy + yx, zx + xz],
    [zx - xz, xy + yx, yy - xx - zz, yz + zy],
    [xy - yx, zx + xz, yz + zy, zz - xx - yy]]);
  const R = [
    [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
    [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
    [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]];
  return p => R.map((row, k) => row[0] * (p[0] - ca[0]) + row[1] * (p[1] - ca[1]) + row[2] * (p[2] - ca[2]) + cb[k]);
}

// Jacobi rotations: zero the off-diagonal numbers one by one until only eigenvalues are left.
function topEigenvector(M) {
  const n = 4, V = M.map((_, i) => M.map((__, j) => +(i === j)));
  for (let sweep = 0; sweep < 50; sweep++) {
    let off = 0;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      off += M[p][q] ** 2;
      if (Math.abs(M[p][q]) < 1e-12) continue;
      const theta = (M[q][q] - M[p][p]) / (2 * M[p][q]);
      const t = (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) { const a = M[k][p], b = M[k][q]; M[k][p] = c * a - s * b; M[k][q] = s * a + c * b; }
      for (let k = 0; k < n; k++) { const a = M[p][k], b = M[q][k]; M[p][k] = c * a - s * b; M[q][k] = s * a + c * b; }
      for (let k = 0; k < n; k++) { const a = V[k][p], b = V[k][q]; V[k][p] = c * a - s * b; V[k][q] = s * a + c * b; }
    }
    if (off < 1e-18) break;
  }
  const top = [0, 1, 2, 3].reduce((b, i) => (M[i][i] > M[b][b] ? i : b), 0);
  return V.map(row => row[top]);
}
