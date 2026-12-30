// A button that opens a pull-down list of receptors with a search box.
// The tab row uses it for "+ Add GPCR".
//
// Keyboard: type to filter, up/down to move, Enter to choose, Escape to close.
import { escape, foundBy, matches, wordsOf } from './index-page.js';

let count = 0;   // gives every picker its own element ids

// rows():    the receptors to offer (index rows), asked for each time it opens
// tag(r):    optional small note on the right of a row
export function createPicker(wrap, { label, rows, onPick, tag = () => '', footer = '' }) {
  const id = `picker-${++count}`;
  wrap.classList.add('picker');
  wrap.innerHTML = `
    <button type="button" class="picker-button" aria-haspopup="listbox" aria-expanded="false"></button>
    <div class="picker-panel" hidden>
      <input type="text" role="combobox" aria-expanded="true" aria-controls="${id}" aria-autocomplete="list"
        aria-label="${escape(label)}" placeholder="Search gene, name or family" autocomplete="off" spellcheck="false">
      <div class="picker-list" role="listbox" id="${id}" aria-label="${escape(label)}"></div>
      ${footer}
    </div>`;
  const button = wrap.querySelector('button'), panel = wrap.querySelector('.picker-panel');
  const input = wrap.querySelector('input'), list = wrap.querySelector('.picker-list');
  let pool = [], options = [], current = 0;

  // With a search: gene names that start with it come first ("drd" -> DRD1, DRD2...).
  // Then those with another name that is or starts like it ("gpr40" -> FFAR1).
  const rank = (r, q) => {
    const names = [r.name, ...(r.also || [])].map(n => n.toLowerCase()), g = String(r.gene).toLowerCase();
    return g === q ? 0 : names.includes(q) ? 1 : g.startsWith(q) ? 2 : names.some(n => n.startsWith(q)) ? 3 : 4;
  };

  function draw() {
    const q = input.value.trim().toLowerCase(), words = wordsOf(q);
    let hits = pool.filter(r => matches(r, words));
    if (q) hits = d3.sort(hits, r => rank(r, q));
    const groups = q ? [['', hits]] : d3.groups(hits, r => r.family);
    options = groups.flatMap(([, rs]) => rs);
    let i = 0;
    const found = r => { const name = foundBy(r, words); return name ? ` · ${escape(name)}` : ''; };
    list.innerHTML = groups.map(([family, rs]) =>
      (family ? `<div class="picker-family" role="presentation">${escape(family)}</div>` : '') +
      rs.map(r => `<div class="picker-row" role="option" id="${id}-${i}" data-i="${i++}">
        <b>${escape(r.gene || r.entry)}</b><span>${escape(r.name)}${found(r)}</span><small>${escape(tag(r))}</small></div>`).join('')).join('');
    if (!hits.length) list.innerHTML = `<p class="picker-note">No GPCR matches “${escape(input.value.trim())}”.</p>`;
    list.scrollTop = 0;
    move(0);
  }

  function move(i) {
    list.querySelector('.current')?.classList.remove('current');
    current = Math.max(0, Math.min(i, options.length - 1));
    const row = list.querySelector(`[data-i="${current}"]`);
    list.querySelectorAll('[aria-selected]').forEach(n => n.removeAttribute('aria-selected'));
    if (!row) { input.removeAttribute('aria-activedescendant'); return; }
    row.classList.add('current');
    row.setAttribute('aria-selected', 'true');
    input.setAttribute('aria-activedescendant', row.id);
    if (current > 0) row.scrollIntoView({ block: 'nearest' });
  }

  function open() {
    pool = rows();
    input.value = '';
    panel.hidden = false;
    button.setAttribute('aria-expanded', 'true');
    panel.style.left = '0px';   // then pull it back in if it runs off the right edge
    const over = panel.getBoundingClientRect().right - (document.documentElement.clientWidth - 8);
    if (over > 0) panel.style.left = `${-over}px`;
    draw();
    input.focus();
  }
  function close(refocus = false) {
    if (panel.hidden) return;
    panel.hidden = true;
    button.setAttribute('aria-expanded', 'false');
    if (refocus) button.focus();
  }
  function pick(i) {
    const r = options[i];
    if (!r) return;
    close(true);
    onPick(r.entry);
  }

  button.addEventListener('click', () => (panel.hidden ? open() : close()));
  input.addEventListener('input', draw);
  input.addEventListener('keydown', e => {
    if (e.key === 'ArrowDown') move(current + 1);
    else if (e.key === 'ArrowUp') move(current - 1);
    else if (e.key === 'Enter') pick(current);
    else if (e.key === 'Escape') close(true);
    else return;
    e.preventDefault();
  });
  list.addEventListener('click', e => {
    const row = e.target.closest('.picker-row');
    if (row) pick(+row.dataset.i);
  });
  panel.addEventListener('click', e => { if (e.target.closest('a')) close(); });
  document.addEventListener('pointerdown', e => { if (!wrap.contains(e.target)) close(); });
  wrap.addEventListener('focusout', e => { if (e.relatedTarget && !wrap.contains(e.relatedTarget)) close(); });

  return { setLabel(html) { button.innerHTML = `${html}<span class="picker-arrow" aria-hidden="true">▾</span>`; } };
}
