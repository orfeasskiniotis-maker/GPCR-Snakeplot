// The structures the user uploaded.
//
// Files stay on the user's computer. They are held in this page's memory, so
// closing or refreshing the page forgets them. Only if the user ticks "Remember on this
// computer" is a file also written to IndexedDB, a database inside this browser.
// Nothing here talks to a server, and index.html has a security policy that makes the browser
// refuse connections to any other site.
import { parseStructure, writeCif, joined, WATER, FileProblem } from './structure-file.js';
import { alignChain, fitOnto } from './align.js';
import { keyFor } from './keys.js';
import { findSecondary } from './secondary.js';

const LONG_FUSION = 25;   // this many residues in a row that are not the GPCR's: a fusion protein
// Molecules that are usually there to make the experiment work: detergents, lipids, buffer, ions.
const ADDITIVES = new Set(('OLA OLB OLC CLR Y01 PLM STE MYS LMT LMN BOG HTG HTO SOG BNG D10 D12 C14 TWT UND POV PC1 PEE PCW LPP PGW PIO CDL ' +
  'PEG PGE PG4 1PE 12P P6G P33 PE5 EDO GOL SO4 PO4 ACT ACM ACY CIT FLC TLA MPD DMS BU1 EPE MES TRS NH4 IOD NO3 FMT ' +
  'NA CL K MG CA ZN HG CD NI MN CO BR UNX UNL').split(' '));

export function createUploads() {
  const files = new Map();     // id -> { id, entry, chain, name, text, remember, added }
  const records = new Map();   // id -> promise of the receptor data built from it
  const listeners = [];
  const changed = () => listeners.forEach(f => f());

  return {
    onChange(f) { listeners.push(f); },
    has: id => files.has(id),
    get: id => files.get(id),
    forEntry: entry => [...files.values()].filter(f => f.entry === entry).sort((a, b) => a.added - b.added),
    // Bring back the files remembered in this browser, when the page opens.
    async restore() {
      try { (await database('readonly', s => s.getAll())).forEach(f => files.set(f.id, f)); }
      catch { /* storage is blocked, for example in a private window: start with none */ }
    },
    // Returns the key of the new structure.
    async add({ entry, chain, name, text }) {
      const id = [...crypto.getRandomValues(new Uint8Array(6))].map(b => 'abcdefghjkmnpqrstuvwxyz23456789'[b % 31]).join('');
      files.set(id, { id, entry, chain, name, text, remember: false, added: Date.now() + files.size / 1000 });
      changed();
      return keyFor(entry, id);
    },
    // Save a file in this browser, or take it out again. Returns false if the browser refuses.
    async remember(id, on) {
      const f = files.get(id);
      if (!f) return false;
      try {
        await database('readwrite', s => (on ? s.put({ ...f, remember: true }) : s.delete(id)));
        f.remember = on;
      } catch { return false; } finally { changed(); }
      return true;
    },
    // Returns false if the copy saved in the browser could not be deleted; the file is then kept in the list.
    async remove(id) {
      const f = files.get(id);
      if (f?.remember) {
        try { await database('readwrite', s => s.delete(id)); } catch { return false; }
      }
      files.delete(id); records.delete(id);
      changed();
      return true;
    },
    // The structure as receptor data, in the same shape as data/receptors/*.json.
    record(id, base, alphaFoldCas) {
      if (!records.has(id)) records.set(id, (async () => buildRecord(files.get(id), base, await alphaFoldCas()))());
      return records.get(id);
    },
  };
}

// One request to the browser's database, as a promise.
function database(mode, action) {
  return new Promise((resolve, reject) => {
    const open = indexedDB.open('gpcr-structures', 1);
    open.onupgradeneeded = () => open.result.createObjectStore('files', { keyPath: 'id' });
    open.onerror = () => reject(open.error);
    open.onsuccess = () => {
      const db = open.result, tx = db.transaction('files', mode);
      const request = action(tx.objectStore('files'));
      tx.oncomplete = () => { db.close(); resolve(request.result); };
      tx.onerror = tx.onabort = () => { db.close(); reject(tx.error); };
    };
  });
}

// How well a chain fits a GPCR, for the upload window and for buildRecord.
export function matchChain(chain, base) {
  const { map, aligned, identical } = alignChain(chain, base.residues.map(r => r.aa).join(''));
  const tm = map.filter((p, i) => p && chain.residues[i].ca && base.residues[p - 1].segment.startsWith('TM')).length;
  const differences = map.flatMap((p, i) => {
    const r = chain.residues[i];
    return p && r.aa !== 'X' && r.aa !== base.residues[p - 1].aa ? [`${base.residues[p - 1].aa}${p}${r.aa}`] : [];
  });
  return { map, aligned, identical, tm, differences };
}

// file: from the list above. base: the GPCR's own data. cas: {residue number: C-alpha} of its AlphaFold model.
export function buildRecord(file, base, cas) {
  const structure = parseStructure(file.text);
  const chain = structure.chains.find(c => c.id === file.chain);
  if (!chain) throw new FileProblem(`Chain ${file.chain} is not in this file.`);
  const { map, differences } = matchChain(chain, base);

  // Put it on the GPCR's AlphaFold model, which the pipeline has already placed on the class
  // reference. So it also lines up with every other GPCR of the class.
  const pairs = map.map((p, i) => [chain.residues[i].ca, p && base.residues[p - 1].segment.startsWith('TM') ? cas.get(p) : null]).filter(([a, b]) => a && b);
  const fit = fitOnto(pairs.map(p => p[0]), pairs.map(p => p[1]));
  if (!fit) throw new FileProblem('Too few helix residues match this GPCR to place the structure.');

  // Residues: the GPCR's list, with what the structure has at each place.
  const seen = new Map();   // residue number in the GPCR -> residue in the file
  map.forEach((p, i) => { if (p) seen.set(p, chain.residues[i]); });
  const residues = base.residues.map(r => {
    const s = seen.get(r.seq), known = s && s.aa !== 'X';
    return { ...r, aa: known ? s.aa : r.aa, plddt: null, missing: !s,
      mutation: known && s.aa !== r.aa ? `${r.aa}${r.seq}${s.aa}` : null,
      fileNumber: s && (s.num !== r.seq || s.icode) ? `${s.num}${s.icode}` : null };
  });

  // Helices, strands and disulfide bonds, from the chain's numbering to the GPCR's.
  const found = findSecondary(chain.residues), ss = base.residues.map(() => '-');
  map.forEach((p, i) => { if (p) ss[p - 1] = found.ss[i]; });
  const disulfides = found.disulfides.map(pair => pair.map(i => map[i])).filter(([a, b]) => a && b);

  const { parts, asym, labelOf, seqOf } = splitParts(structure, chain, map);
  return { ...base, key: keyFor(base.entry_name, file.id), base, residues, ss: ss.join(''), disulfides,
    upload: { name: file.name, chain: file.chain, differences, resolved: seen.size, rmsd: fit.rmsd, used: fit.used },
    model: { text: writeCif(file.name, parts, fit.move), view: base.model.view, asym, labelOf, seqOf,
      parts: groupParts(parts) } };
}

// Cut the file into parts that can be shown and hidden, each with its own chain id for the viewer.
function splitParts(structure, chain, map) {
  const parts = [];
  // Number the residues for the viewer: +1 along the chain, +2 where something is missing, so
  // it draws a gap there.
  const numbered = residues => {
    let label = 0;
    return residues.map((r, i) => ({ r, label: label += i && !joined(residues[i - 1], r) ? 2 : 1 }));
  };
  const add = (kind, name, about, type, residues) => {
    const p = { asym: `${kind[0].toUpperCase()}${parts.length + 1}`, kind, name, about, type, residues };
    parts.push(p);
    return p;
  };

  const own = [], fusion = [];
  for (let i = 0; i < map.length;) {
    let j = i;
    while (j < map.length && !map[j] === !map[i]) j++;
    (map[i] || j - i < LONG_FUSION ? own : fusion).push(...chain.residues.slice(i, j));
    i = j;
  }
  const receptor = add('receptor', 'Receptor', chain.about, 'polymer', numbered(own));
  if (fusion.length) add('fusion', 'Fusion protein', `Part of chain ${chain.id} that is not the GPCR`, 'polymer', numbered(fusion));
  structure.chains.filter(c => c !== chain).forEach(c =>
    add('protein', `Chain ${c.id}`, c.about, 'polymer', numbered(c.residues)));
  structure.hets.filter(r => !WATER.has(r.name)).forEach(r =>
    add(ADDITIVES.has(r.name) ? 'additive' : 'ligand', r.name, '', 'non-polymer', [{ r }]));
  const waters = structure.hets.filter(r => WATER.has(r.name));
  if (waters.length) add('water', 'Water', '', 'water', waters.map(r => ({ r })));

  const seqOfResidue = new Map(chain.residues.map((r, i) => [r, map[i]]));
  const labelOf = new Map(), seqOf = new Map();
  receptor.residues.forEach(({ r, label }) => {
    const seq = seqOfResidue.get(r);
    if (seq) { labelOf.set(seq, label); seqOf.set(label, seq); }
  });
  return { parts, asym: receptor.asym, labelOf, seqOf };
}

// The show/hide buttons: one for each other protein, one for all ligands, one for all
// lipids and ions, and one for water (hidden at first).
function groupParts(parts) {
  const out = [];
  const one = p => ({ id: p.asym, kind: p.kind, name: p.name, about: p.about, asyms: [p.asym], short: p.residues.length <= 30 });
  parts.filter(p => p.type === 'polymer').forEach(p => out.push(one(p)));
  [['ligand', 'Ligands'], ['additive', 'Lipids and ions'], ['water', 'Water']].forEach(([kind, name]) => {
    const ps = parts.filter(p => p.kind === kind);
    if (!ps.length) return;
    const names = [...new Set(ps.map(p => p.name))];
    out.push({ id: kind, kind, name: kind === 'ligand' && names.length === 1 ? `Ligand ${names[0]}` : name,
      about: kind === 'water' ? '' : names.join(', '), asyms: ps.map(p => p.asym), off: kind === 'water' });
  });
  return out;
}
