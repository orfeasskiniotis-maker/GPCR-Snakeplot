// Read a PDB or mmCIF file, and write one back for the 3D viewer.
//
// Everything here works on text that is already in the browser; nothing is
// fetched or sent. Both formats become the same simple list of chains:
//
//   { name, chains: [{ id, about, residues: [...] }], hets: [residue, ...] }
//   residue: { name: 'ASP', aa: 'D', num: 113, icode: '', chain: 'R', atoms: [...], ca: [x, y, z] }
//   atom:    { name, el, alt, x, y, z, occ, b }
//
// chains hold polymers (receptor, G protein, nanobody...); hets hold ligands,
// lipids, ions and waters.

const THREE = { ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G', HIS: 'H', ILE: 'I',
  LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S', THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V',
  // Common modified residues and names used by simulation programs, read as their parent.
  MSE: 'M', SEP: 'S', TPO: 'T', PTR: 'Y', CSO: 'C', CME: 'C', YCM: 'C', CAS: 'C', CSD: 'C', CYX: 'C', CYM: 'C', P1L: 'C',
  HID: 'H', HIE: 'H', HIP: 'H', HSD: 'H', HSE: 'H', HSP: 'H', ASH: 'D', GLH: 'E', LYN: 'K', PCA: 'E', HYP: 'P' };
const NUCLEOTIDES = new Set(['A', 'C', 'G', 'U', 'DA', 'DC', 'DG', 'DT']);
export const WATER = new Set(['HOH', 'WAT', 'DOD', 'H2O', 'TIP', 'TIP3', 'SOL']);

// A problem to show the user, as opposed to a bug.
export class FileProblem extends Error {}

export function parseStructure(text) {
  const isCif = /^\s*_atom_site\./m.test(text);
  if (!isCif && !/^(ATOM {2}|HETATM)/m.test(text)) throw new FileProblem('No atoms found. Is this a PDB or mmCIF file?');
  const { atoms, about } = isCif ? readCif(text) : readPdb(text);
  if (!atoms.length) throw new FileProblem('No atoms found in this file.');
  return group(atoms, about);
}

// ------------------------------------------------------------------- PDB
// Fixed columns. Only the first model of an NMR ensemble is used.
function readPdb(text) {
  const atoms = [], compound = [];
  for (const line of text.split(/\r?\n/)) {
    const rec = line.slice(0, 6);
    if (rec === 'ENDMDL') break;
    if (rec === 'COMPND') compound.push(line.slice(10, 80).trim());
    if (rec !== 'ATOM  ' && rec !== 'HETATM') continue;
    const name = line.slice(12, 16).trim();
    atoms.push({
      het: rec === 'HETATM', polymer: null, name, alt: line[16]?.trim() || '', res: line.slice(17, 21).trim(),
      chain: line[21]?.trim() || line.slice(72, 76).trim() || 'A', num: parseInt(line.slice(22, 26), 10), icode: line[26]?.trim() || '',
      x: +line.slice(30, 38), y: +line.slice(38, 46), z: +line.slice(46, 54),
      occ: number(line.slice(54, 60), 1), b: number(line.slice(60, 66), 0),
      el: line.slice(76, 78).trim() || elementOf(name, line.slice(12, 14)),
    });
  }
  // COMPND lines name the molecules: "MOL_ID: 1; MOLECULE: BETA-2...; CHAIN: R;"
  const about = new Map();
  let molecule = '';
  compound.join(' ').split(';').forEach(part => {
    const m = part.trim().match(/^(MOLECULE|CHAIN):\s*(.*)$/);
    if (m?.[1] === 'MOLECULE') molecule = m[2];
    if (m?.[1] === 'CHAIN') m[2].split(',').forEach(c => about.set(c.trim(), molecule));
  });
  return { atoms, about };
}
const number = (s, fallback) => { const v = parseFloat(s); return Number.isFinite(v) ? v : fallback; };
// Older files leave the element column empty: columns 13-14 then hold it, right-aligned.
function elementOf(name, cols) {
  const two = cols.trim().replace(/[^A-Za-z]/g, '');
  if (cols[0] !== ' ' && two.length === 2 && !/^[HCNOS]/.test(two)) return two;
  return name.replace(/[^A-Za-z]/g, '')[0] || 'C';
}

// ----------------------------------------------------------------- mmCIF
// The tokens of a CIF file: words, quoted strings and ;multi-line text;
function* tokens(text) {
  const re = /(?:^|\n);([\s\S]*?)\n;(?=\s|$)|#[^\n]*|'((?:[^'\n]|'(?=\S))*)'(?=\s|$)|"((?:[^"\n]|"(?=\S))*)"(?=\s|$)|\S+/g;
  let m;
  while ((m = re.exec(text))) {
    const quoted = m[1] ?? m[2] ?? m[3];
    if (quoted !== undefined) yield { v: quoted, quoted: true };
    else if (m[0][0] !== '#') yield { v: m[0], quoted: false };
  }
}

// The tables we need, as {category: [{column: value}, ...]}.
function readTables(text, wanted) {
  const out = Object.fromEntries(wanted.map(w => [w, []]));
  let loop = null, single = null;
  const isKey = t => !t.quoted && t.v[0] === '_';
  const isWord = t => !t.quoted && /^(loop_|data_|save_|stop_|global_)/i.test(t.v);
  const store = row => { const cat = loop.cat; if (out[cat]) out[cat].push(row); };
  let row = null, n = 0, blocks = 0;
  for (const t of tokens(text)) {
    if (isWord(t)) {
      if (/^data_/i.test(t.v) && ++blocks > 1 && out[wanted[0]].length) break;   // only the first data block with atoms
      loop = /^loop_/i.test(t.v) ? { keys: [], cat: '', open: true } : null;
      single = null; row = null; n = 0;
      continue;
    }
    if (isKey(t) && (!loop || loop.open || n === 0)) {
      const dot = t.v.indexOf('.'), cat = t.v.slice(1, dot).toLowerCase(), key = t.v.slice(dot + 1);
      if (loop?.open) { loop.cat = cat; loop.keys.push(key); continue; }
      loop = null; single = { cat, key };
      continue;
    }
    if (loop) {
      loop.open = false;
      if (!out[loop.cat]) { n = (n + 1) % loop.keys.length; continue; }
      if (n === 0) row = {};
      row[loop.keys[n]] = t.quoted ? t.v : t.v === '.' || t.v === '?' ? null : t.v;
      if (++n === loop.keys.length) { store(row); n = 0; }
    } else if (single && out[single.cat]) {   // "_entity.id 1": a table with one row
      (out[single.cat][0] ??= {})[single.key] = t.v;
      single = null;
    }
  }
  return out;
}

function readCif(text) {
  const t = readTables(text, ['atom_site', 'entity']);
  const rows = t.atom_site, firstModel = rows[0]?.pdbx_PDB_model_num;
  const names = new Map(t.entity.map(e => [e.id, e.pdbx_description]));
  // label_seq_id is only set for polymers. Some programs leave it out altogether.
  const hasSeqIds = rows.some(r => r.label_seq_id != null);
  const about = new Map();
  const atoms = rows.filter(r => r.pdbx_PDB_model_num === firstModel).map(r => {
    const chain = r.auth_asym_id ?? r.label_asym_id ?? 'A', name = r.label_atom_id ?? r.auth_atom_id ?? '';
    const polymer = hasSeqIds ? r.label_seq_id != null : null;
    if (polymer && names.get(r.label_entity_id)) about.set(chain, names.get(r.label_entity_id));
    return {
      het: r.group_PDB === 'HETATM', polymer, name, alt: r.label_alt_id ?? '', res: r.label_comp_id ?? r.auth_comp_id ?? 'UNK',
      chain, num: parseInt(r.auth_seq_id ?? r.label_seq_id, 10), icode: r.pdbx_PDB_ins_code ?? '',
      x: +r.Cartn_x, y: +r.Cartn_y, z: +r.Cartn_z, occ: number(r.occupancy, 1), b: number(r.B_iso_or_equiv, 0),
      el: r.type_symbol ?? elementOf(name, ' '),
    };
  });
  return { atoms, about };
}

// ------------------------------------------------- atoms -> residues -> chains
function group(atoms, about) {
  const residues = [];
  let last = null;
  for (const a of atoms) {
    if (![a.x, a.y, a.z].every(Number.isFinite)) throw new FileProblem('Some atom coordinates cannot be read.');
    if (!last || last.chain !== a.chain || last.num !== a.num || last.icode !== a.icode || last.name !== a.res) {
      last = { chain: a.chain, num: a.num, icode: a.icode, name: a.res, het: a.het, polymer: a.polymer, atoms: [] };
      residues.push(last);
    }
    last.atoms.push({ name: a.name, el: a.el, alt: a.alt, x: a.x, y: a.y, z: a.z, occ: a.occ, b: a.b });
  }
  const at = (r, name) => { const a = r.atoms.find(x => x.name === name); return a && [a.x, a.y, a.z]; };
  const chains = new Map(), hets = [];
  residues.forEach((r, i) => {
    r.ca = at(r, 'CA') || null;
    r.aa = THREE[r.name] || 'X';
    // Without label_seq_id: ATOM records of amino acids and nucleotides are polymer, and so
    // is a modified residue (HETATM) that is bonded to a neighbour in the chain.
    const backbone = r.ca && at(r, 'N') && at(r, 'C');
    const bonded = o => o && o.chain === r.chain && (near(at(r, 'N'), at(o, 'C'), 1.8) || near(at(r, 'C'), at(o, 'N'), 1.8));
    const polymer = !WATER.has(r.name) && (r.polymer ??
      ((!r.het && (r.ca && r.aa !== 'X' || !!backbone || NUCLEOTIDES.has(r.name))) || (backbone && (bonded(residues[i - 1]) || bonded(residues[i + 1])))));
    if (!polymer) { hets.push(r); return; }
    if (!chains.has(r.chain)) chains.set(r.chain, { id: r.chain, about: about.get(r.chain) || '', residues: [] });
    const list = chains.get(r.chain).residues, prev = list[list.length - 1];
    // Two amino acids modelled at one position: keep the first for the sequence, both for 3D.
    if (prev && prev.num === r.num && prev.icode === r.icode) { (prev.others ??= []).push(r); return; }
    list.push(r);
  });
  return { chains: [...chains.values()], hets };
}

export function near(a, b, limit) {
  return !!a && !!b && Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) < limit;
}
// Is residue b the next one along the chain after a, with nothing missing between them?
export const joined = (a, b) => (a.ca && b.ca ? near(a.ca, b.ca, 4.5) : b.num - a.num === 1);

// ----------------------------------------------------------- write mmCIF
// The viewer always gets a small mmCIF written here, never the original file. That
// way each part (receptor, G protein, ligand...) has its own label_asym_id, by which
// the viewer can show, hide and colour it, and coordinates can be moved.
//
// parts: [{ asym, type: 'polymer' | 'non-polymer' | 'water', residues: [{ r, label }] }]
// move: function [x, y, z] -> [x, y, z]
export function writeCif(name, parts, move) {
  const q = s => (s === '' || s == null ? '.' : /^[\w+-][\w.*+-]*$/.test(s) ? s : s.includes('"') ? `'${s}'` : `"${s}"`);
  const out = [`data_${name.replace(/[^\w-]+/g, '_') || 'structure'}`, '#', 'loop_', '_entity.id', '_entity.type'];
  parts.forEach((p, i) => out.push(`${i + 1} ${p.type}`));
  // Tell the viewer which unusual residues belong to the protein chain.
  const comps = new Map();
  parts.forEach(p => p.residues.forEach(({ r }) => [r, ...(r.others || [])].forEach(x => comps.set(x.name, p.type !== 'polymer' ? comps.get(x.name) || 'non-polymer'
    : NUCLEOTIDES.has(x.name) ? (x.name[0] === 'D' ? 'DNA linking' : 'RNA linking') : x.name === 'GLY' ? 'peptide linking' : 'L-peptide linking'))));
  out.push('#', 'loop_', '_chem_comp.id', '_chem_comp.type');
  comps.forEach((type, id) => out.push(`${q(id)} '${type}'`));
  out.push('#', 'loop_', ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id',
    'label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy', 'B_iso_or_equiv',
    'auth_seq_id', 'auth_asym_id', 'pdbx_PDB_model_num'].map(k => `_atom_site.${k}`));
  let id = 0;
  parts.forEach((p, i) => p.residues.forEach(({ r, label }) => [r, ...(r.others || [])].forEach(res => res.atoms.forEach(a => {
    const [x, y, z] = move([a.x, a.y, a.z]);
    out.push([p.type === 'polymer' ? 'ATOM' : 'HETATM', ++id, q(a.el), q(a.name), q(a.alt), q(res.name), p.asym, i + 1,
      p.type === 'polymer' ? label : '.', res.icode ? q(res.icode) : '?', x.toFixed(3), y.toFixed(3), z.toFixed(3), a.occ, a.b,
      Number.isFinite(res.num) ? res.num : 0, q(res.chain), 1].join(' '));
  }))));
  return out.join('\n') + '\n#\n';
}
