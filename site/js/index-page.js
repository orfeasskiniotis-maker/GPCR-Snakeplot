// The full list (#all): every receptor, grouped by class, ligand type and family, with a
// search box that matches gene, receptor name, other names, UniProt name, accession or family.

export const escape = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

// Lower case, with Greek letters written out: "β2" -> "beta2".
const GREEK = { α: 'alpha', β: 'beta', γ: 'gamma', δ: 'delta', κ: 'kappa', μ: 'mu', µ: 'mu' };
const plain = s => String(s).toLowerCase().replace(/[αβγδκμµ]/g, c => GREEK[c]);
// A name without spaces and hyphens, so that "beta2" also finds "Beta-2".
const joined = s => plain(s).replace(/[^a-z0-9]/g, '');
const texts = new Map();   // index row -> what a search is matched against
function textsOf(r) {
  if (!texts.has(r)) {
    const names = [r.gene, r.name, r.entry, r.accession, r.family, r.ligand_type, ...(r.also || [])];
    // Joined names only help words with a digit in them; for others they would give chance hits.
    texts.set(r, { text: names.map(plain).join(' | '), joined: names.map(joined).join(' | ') });
  }
  return texts.get(r);
}
export const wordsOf = query => plain(query).split(/\s+/).filter(Boolean);
const has = ({ text, joined: tight }, word) => text.includes(word) || (/\d/.test(word) && joined(word).length > 1 && tight.includes(joined(word)));
// Does this receptor match every word? r.also holds its other names (pipeline/names.py).
export const matches = (r, words) => words.every(w => has(textsOf(r), w));
// The other name that a search found it by, if the names on screen do not show why it is there.
export function foundBy(r, words) {
  const shown = [r.gene, r.name, r.entry, r.accession, r.family, r.ligand_type];
  const asText = list => ({ text: list.map(plain).join(' | '), joined: list.map(joined).join(' | ') });
  const left = words.filter(w => !has(asText(shown), w));
  if (!left.length) return '';
  const count = name => left.filter(w => has(asText([name]), w)).length;
  return (r.also || []).reduce((best, name) => (count(name) > count(best) ? name : best), '');
}

export function renderIndex(index, { list, search, summary }) {
  const CLASS_NAMES = { A: 'Class A (Rhodopsin)', B1: 'Class B1 (Secretin)',
    B2: 'Class B2 (Adhesion)', C: 'Class C (Glutamate)', F: 'Class F (Frizzled)',
    O1: 'Class O1 (Olfactory, family 51, 52, 56)', O2: 'Class O2 (Olfactory, the other families)', T2: 'Class T2 (Taste 2)' };
  const families = new Set(index.map(r => r.family)).size;
  const perClass = d3.rollups(index, v => v.length, r => r.class)
    .map(([c, n]) => `${n} Class ${c}`).join(', ');
  summary.textContent = `${index.length} human receptors (${perClass}) in ${families} families. ` +
    'Each page shows a template-based snake plot next to the AlphaFold model.';

  function draw() {
    const words = wordsOf(search.value);
    const hits = index.filter(r => matches(r, words));
    const why = r => { const name = foundBy(r, words); return name ? ` · ${escape(name)}` : ''; };
    if (!hits.length) { list.innerHTML = `<p class="empty">No receptor matches “${escape(search.value)}”.</p>`; return; }
    const byClass = d3.groups(hits, r => r.class, r => r.ligand_type || 'Other', r => r.family);
    list.innerHTML = byClass.map(([cls, types]) => `
      <h2 class="class-head">${escape(CLASS_NAMES[cls] || 'Class ' + cls)}</h2>
      ${types.map(([type, fams]) => `
      <h3 class="ltype">${escape(type)}</h3>
      ${fams.map(([fam, rs]) => `
        <h4 class="family">${escape(fam)} <span class="count">${rs.length}</span></h4>
        <div class="rec-grid">
          ${rs.map(r => `<a class="rec" href="#${r.entry}">
              <span class="g">${escape(r.gene || r.entry)}</span>
              <span class="p" title="Mean AlphaFold pLDDT">pLDDT ${r.mean_plddt.toFixed(0)}</span>
              <span class="n">${escape(r.name)}${why(r) || ` · ${escape(r.entry)}`}</span>
            </a>`).join('')}
        </div>`).join('')}`).join('')}`).join('');
  }
  search.addEventListener('input', draw);
  draw();
}
