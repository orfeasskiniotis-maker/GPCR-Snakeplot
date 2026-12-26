// The row of GPCR tabs at the top of the page, and the comparison.
//
// Every open receptor is one tab, whether or not it is being compared; it only
// goes away when it is closed with ×. Each tab has a Compare tick box. The ticked
// receptors (2 to MAX_COMPARE, one class) are the comparison. It is remembered
// while you look at a single receptor, and the "Compare (n)" tab brings it back.
//
// This file never draws a plot. It changes the address hash and main.js listens:
//   #adrb2_human                one receptor
//   #adrb2_human+drd2_human     a comparison
//   #adrb2_human~k3x9q          a structure the user uploaded (keys.js)
// A GPCR has one tab however many structures it has. The tab remembers which one was
// shown last; the Structure menu (structure-menu.js) switches between them.
// Tabs and comparison are kept in sessionStorage, so a reload keeps them while
// opening the site fresh starts from DEFAULT_TABS.

import { createPicker } from './picker.js';
import { COMPARE_COLORS } from './colors.js';
import { entryOf, fileOf } from './keys.js';

export const DEFAULT_TABS = ['adrb2_human', 'drd2_human'];   // the first one is the opening page
export const MAX_COMPARE = COMPARE_COLORS.length;            // 4
const KEY = 'gpcr-tabs';

// known: Map(entry name -> index row). uploads: the user's structures (uploads.js).
// onChange(): called after every redraw.
export function createTabs(el, known, uploads, { onChange }) {
  let open = [];        // entry names, in tab order
  let compared = [];    // the comparison: empty, or 2 to MAX_COMPARE keys
  let active = null;    // the key shown on its own (null: comparison or list)
  const shown = new Map();   // entry name -> the key its tab shows, if not the AlphaFold model
  let comparing = false;
  const slots = new Map();   // compared key -> colour number, so removing one keeps the others' colours
  const all = [...known.values()];
  const geneOf = key => known.get(entryOf(key)).gene || entryOf(key);
  const nameOf = key => (fileOf(key) ? `${geneOf(key)} (${uploads.get(fileOf(key))?.name})` : geneOf(key));
  const classOf = key => known.get(entryOf(key)).class;
  const keyOf = entry => shown.get(entry) || entry;
  const exists = key => known.has(entryOf(key)) && (!fileOf(key) || uploads.has(fileOf(key)));
  const isOf = entry => key => entryOf(key) === entry;

  read();

  // The tabs are redrawn often; the pull-down stays, so typing is never interrupted.
  const strip = node('div', 'tab-strip', ''), addWrap = node('div', '', '');
  el.replaceChildren(strip, addWrap);

  createPicker(addWrap, {
    label: 'Add a GPCR',
    rows: () => all,
    tag: r => (open.includes(r.entry) ? 'open' : `Class ${r.class}`),
    onPick: entry => { location.hash = keyOf(entry); },   // main.js shows it, which adds the tab
    footer: `<a class="picker-all" href="#all">Browse all ${all.length} by family</a>`,
  }).setLabel('+ Add GPCR');

  // ------------------------------------------------------------ comparison
  // What the next ticked receptor joins: the comparison, or if there is none
  // for this class, the receptor on screen.
  function base() {
    if (comparing || !active) return compared;
    return compared.length && classOf(compared[0]) === classOf(active) ? compared : [active];
  }
  // Why a key cannot join, or '' if it can. (One class: they share a template.)
  function blockedBecause(key) {
    const b = base();
    if (!b.length || b.includes(key)) return '';
    if (classOf(key) !== classOf(b[0])) return `${geneOf(key)} is Class ${classOf(key)} and ${geneOf(b[0])} is Class ${classOf(b[0])}. Only GPCRs of the same class can be compared.`;
    if (b.length >= MAX_COMPARE) return `You can compare up to ${MAX_COMPARE}. Untick one first.`;
    return '';
  }
  function add(key) {
    if (!blockedBecause(key)) location.hash = [...new Set([...base(), key])].join('+');
  }
  function setCompared(keys) {
    compared = keys.length > 1 ? keys : [];
    [...slots.keys()].forEach(e => { if (!compared.includes(e)) slots.delete(e); });
    compared.forEach(e => {
      if (slots.has(e)) return;
      const used = new Set(slots.values());
      slots.set(e, COMPARE_COLORS.findIndex((_, i) => !used.has(i)));
    });
    save();
  }
  // Take keys out of the comparison: all structures of a GPCR (its tab stays), or just one.
  function untick(out) {
    const gone = compared.find(out), rest = compared.filter(k => !out(k));
    if (comparing && rest.length > 1) { location.hash = rest.join('+'); return; }
    setCompared(rest);
    if (comparing) location.hash = rest[0] || gone;   // one left: show it as a normal page
    else draw();
  }
  function close(entry) {
    const i = open.indexOf(entry);
    open = open.filter(e => e !== entry);
    save();
    const next = () => keyOf(open[Math.min(i, open.length - 1)]);
    if (compared.some(isOf(entry))) {
      if (comparing && compared.every(isOf(entry))) { setCompared([]); location.hash = next(); return; }
      untick(isOf(entry));
    }
    if (active && entryOf(active) === entry) location.hash = next();
    else draw();
  }

  // --------------------------------------------------------------- storage
  function read() {
    let saved = null;
    try { saved = JSON.parse(sessionStorage.getItem(KEY)); } catch { /* storage blocked: use the defaults */ }
    const valid = list => (Array.isArray(list) ? list.filter(e => known.has(e)) : []);
    open = valid(saved?.open);
    if (!open.length) open = DEFAULT_TABS.filter(e => known.has(e));
    // Structures that were not remembered are gone after a reload.
    const keys = list => (Array.isArray(list) ? list.filter(k => typeof k === 'string' && exists(k) && open.includes(entryOf(k))) : []);
    keys(saved?.shown).forEach(k => shown.set(entryOf(k), k));
    setCompared(keys(saved?.compared));
  }
  function save() {
    try { sessionStorage.setItem(KEY, JSON.stringify({ open, compared, shown: [...shown.values()] })); } catch { /* tabs still work, just not after a reload */ }
  }

  // --------------------------------------------------------------- drawing
  function node(tag, className, text, title) {
    const n = document.createElement(tag);
    n.className = className;
    n.textContent = text;
    if (title) { n.title = title; n.setAttribute('aria-label', title); }
    return n;
  }

  function drawTab(entry) {
    const key = keyOf(entry), isActive = !!active && entryOf(active) === entry;
    const tab = node('div', `tab${isActive ? ' active' : ''}`, '');
    const link = node('a', 'tab-link', geneOf(entry));
    link.title = known.get(entry).name + (fileOf(key) ? `, your structure ${uploads.get(fileOf(key))?.name}` : '');
    link.href = `#${key}`;
    if (isActive) link.setAttribute('aria-current', 'page');
    const mine = compared.filter(isOf(entry));
    if (comparing) link.prepend(...mine.map(k => {   // the colours it has in the plots and in 3D
      const dot = node('span', 'tab-dot', '');
      dot.style.background = COMPARE_COLORS[slots.get(k)];
      return dot;
    }));
    tab.append(link);

    // The tick box. A receptor cannot be compared with itself here, so the one on
    // screen has none until there is a comparison it could join. (Two structures
    // of one GPCR are compared from the Structure menu.)
    const ticked = mine.length > 0, b = base();
    if (ticked || (b.length && !b.some(isOf(entry)))) {
      const why = ticked ? '' : blockedBecause(key);
      const box = node('button', `tab-compare${ticked ? ' on' : ''}`, 'Compare',
        ticked ? `Take ${geneOf(entry)} out of the comparison` : why || `Compare ${nameOf(key)} with ${b.map(nameOf).join(', ')}`);
      box.setAttribute('aria-pressed', String(ticked));
      if (why) box.setAttribute('aria-disabled', 'true');   // greyed out, but the reason still shows on hover
      box.addEventListener('click', () => (ticked ? untick(isOf(entry)) : add(key)));
      tab.append(box);
    }
    if (open.length > 1) {
      const x = node('button', 'tab-close', '×', `Close ${geneOf(entry)}`);
      x.addEventListener('click', () => close(entry));
      tab.append(x);
    }
    return tab;
  }

  function draw() {
    const tabs = open.map(drawTab);
    if (compared.length) {
      const tab = node('div', `tab${comparing ? ' active' : ''}`, '');
      const link = node('a', 'tab-link', `Compare (${compared.length})`);
      link.title = compared.map(nameOf).join(', ');
      link.href = `#${compared.join('+')}`;
      if (comparing) link.setAttribute('aria-current', 'page');
      tab.append(link);
      tabs.push(tab);
    }
    strip.replaceChildren(...tabs);
    const list = !active && !comparing;
    addWrap.classList.toggle('active', list);   // the full list belongs to "+ Add GPCR"
    onChange();
  }

  return {
    get open() { return [...open]; },
    get base() { return [...base()]; },
    colorOf: key => COMPARE_COLORS[slots.get(key) ?? 0],
    exists,
    get firstKey() { return keyOf(open[0]); },
    // Give a key a tab without going there.
    openQuietly(key) {
      if (!open.includes(entryOf(key))) open.push(entryOf(key));
      if (fileOf(key) && !shown.has(entryOf(key))) shown.set(entryOf(key), key);
      save();
    },
    // For the Compare tick boxes in the Structure menu.
    isCompared: key => compared.includes(key),
    blockedBecause,
    toggleCompare: key => (compared.includes(key) ? untick(k => k === key) : add(key)),
    // An uploaded structure was deleted: stop using it.
    forget(key) {
      if (shown.get(entryOf(key)) === key) shown.delete(entryOf(key));
      if (compared.includes(key)) {
        const rest = compared.filter(k => k !== key), wasShowing = comparing;
        setCompared(rest);
        if (wasShowing) { location.hash = rest.join('+') || entryOf(key); return; }
      }
      save();
      if (active === key) location.hash = entryOf(key); else draw();
    },
    // Redraw for what is on screen: [] = the list, one key = its page, more = a comparison.
    show(keys) {
      keys.forEach(k => { if (!open.includes(entryOf(k))) open.push(entryOf(k)); });
      comparing = keys.length > 1;
      active = keys.length === 1 ? keys[0] : null;
      if (active) fileOf(active) ? shown.set(entryOf(active), active) : shown.delete(entryOf(active));
      if (comparing) setCompared(keys); else save();
      draw();
    },
  };
}
