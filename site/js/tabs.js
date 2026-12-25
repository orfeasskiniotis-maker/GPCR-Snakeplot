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
// Tabs and comparison are kept in sessionStorage, so a reload keeps them while
// opening the site fresh starts from DEFAULT_TABS.

import { createPicker } from './picker.js';
import { COMPARE_COLORS } from './colors.js';

export const DEFAULT_TABS = ['adrb2_human', 'drd2_human'];   // the first one is the opening page
export const MAX_COMPARE = COMPARE_COLORS.length;            // 4
const KEY = 'gpcr-tabs';

// known: Map(entry name -> index row). onChange(): called after every redraw.
export function createTabs(el, known, { onChange }) {
  let open = [];        // entry names, in tab order
  let compared = [];    // the comparison: empty, or 2 to MAX_COMPARE entry names
  let active = null;    // the receptor shown on its own (null: comparison or list)
  let comparing = false;
  const slots = new Map();   // compared entry -> colour number, so removing one keeps the others' colours
  const all = [...known.values()];
  const nameOf = entry => known.get(entry).gene || entry;
  const classOf = entry => known.get(entry).class;

  read();

  // The tabs are redrawn often; the pull-downs stay, so typing is never interrupted.
  const strip = node('div', 'tab-strip', ''), addWrap = node('div', '', ''), compareWrap = node('div', '', '');
  el.replaceChildren(strip, addWrap, compareWrap);

  createPicker(addWrap, {
    label: 'Add a GPCR',
    rows: () => all,
    tag: r => (open.includes(r.entry) ? 'open' : `Class ${r.class}`),
    onPick: entry => { location.hash = entry; },   // main.js shows it, which adds the tab
    footer: `<a class="picker-all" href="#all">Browse all ${all.length} by family</a>`,
  }).setLabel('+ Add GPCR');

  const comparePicker = createPicker(compareWrap, {
    label: 'Compare with a GPCR',
    rows: () => all.filter(r => !blockedBecause(r.entry) && !base().includes(r.entry)),
    tag: r => (open.includes(r.entry) ? 'open' : ''),
    blocked: () => all.filter(r => blockedBecause(r.entry) || base().includes(r.entry)),
    note: r => blockedBecause(r.entry)
      || (compared.includes(r.entry) ? `${nameOf(r.entry)} is already in the comparison.` : `${nameOf(r.entry)} is the one you are viewing.`),
    onPick: add,
  });

  // ------------------------------------------------------------ comparison
  // What the next ticked receptor joins: the comparison, or if there is none
  // for this class, the receptor on screen.
  function base() {
    if (comparing || !active) return compared;
    return compared.length && classOf(compared[0]) === classOf(active) ? compared : [active];
  }
  // Why an entry cannot join, or '' if it can. (One class: they share a template.)
  function blockedBecause(entry) {
    const b = base();
    if (!b.length || b.includes(entry)) return '';
    if (classOf(entry) !== classOf(b[0])) return `${nameOf(entry)} is Class ${classOf(entry)} and ${nameOf(b[0])} is Class ${classOf(b[0])}. Only GPCRs of the same class can be compared.`;
    if (b.length >= MAX_COMPARE) return `You can compare up to ${MAX_COMPARE}. Untick one first.`;
    return '';
  }
  function add(entry) {
    if (!blockedBecause(entry)) location.hash = [...new Set([...base(), entry])].join('+');
  }
  function setCompared(entries) {
    compared = entries.length > 1 ? entries : [];
    [...slots.keys()].forEach(e => { if (!compared.includes(e)) slots.delete(e); });
    compared.forEach(e => {
      if (slots.has(e)) return;
      const used = new Set(slots.values());
      slots.set(e, COMPARE_COLORS.findIndex((_, i) => !used.has(i)));
    });
    save();
  }
  // Take an entry out of the comparison. Its tab stays.
  function untick(entry) {
    const rest = compared.filter(e => e !== entry);
    if (comparing && rest.length > 1) { location.hash = rest.join('+'); return; }
    setCompared(rest);
    if (comparing) location.hash = rest[0];   // one left: show it as a normal page
    else draw();
  }
  function close(entry) {
    const i = open.indexOf(entry);
    open = open.filter(e => e !== entry);
    save();
    if (compared.includes(entry)) untick(entry);
    if (entry === active) location.hash = open[Math.min(i, open.length - 1)];
    else draw();
  }

  // --------------------------------------------------------------- storage
  function read() {
    let saved = null;
    try { saved = JSON.parse(sessionStorage.getItem(KEY)); } catch { /* storage blocked: use the defaults */ }
    const valid = list => (Array.isArray(list) ? list.filter(e => known.has(e)) : []);
    open = valid(saved?.open);
    if (!open.length) open = DEFAULT_TABS.filter(e => known.has(e));
    setCompared(valid(saved?.compared).filter(e => open.includes(e)));
  }
  function save() {
    try { sessionStorage.setItem(KEY, JSON.stringify({ open, compared })); } catch { /* tabs still work, just not after a reload */ }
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
    const tab = node('div', `tab${entry === active ? ' active' : ''}`, '');
    const link = node('a', 'tab-link', nameOf(entry));
    link.title = known.get(entry).name;
    link.href = `#${entry}`;
    if (entry === active) link.setAttribute('aria-current', 'page');
    if (comparing && compared.includes(entry)) {
      const dot = node('span', 'tab-dot', '');   // the colour it has in the plots and in 3D
      dot.style.background = COMPARE_COLORS[slots.get(entry)];
      link.prepend(dot);
    }
    tab.append(link);

    // The tick box. A receptor cannot be compared with itself, so the one on
    // screen has none until there is a comparison it could join.
    const ticked = compared.includes(entry), b = base();
    if (ticked || (b.length && !b.includes(entry))) {
      const why = ticked ? '' : blockedBecause(entry);
      const box = node('button', `tab-compare${ticked ? ' on' : ''}`, 'Compare',
        ticked ? `Take ${nameOf(entry)} out of the comparison` : why || `Compare ${nameOf(entry)} with ${b.map(nameOf).join(', ')}`);
      box.setAttribute('aria-pressed', String(ticked));
      if (why) box.setAttribute('aria-disabled', 'true');   // greyed out, but the reason still shows on hover
      box.addEventListener('click', () => (ticked ? untick(entry) : add(entry)));
      tab.append(box);
    }
    if (open.length > 1) {
      const x = node('button', 'tab-close', '×', `Close ${nameOf(entry)}`);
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
    compareWrap.hidden = list || base().length >= MAX_COMPARE;
    comparePicker.setLabel(base() === compared ? 'Add to comparison…' : 'Compare with…');
    onChange();
  }

  return {
    get open() { return [...open]; },
    get base() { return [...base()]; },
    colorOf: entry => COMPARE_COLORS[slots.get(entry) ?? 0],
    // Redraw for what is on screen: [] = the list, one entry = its page, more = a comparison.
    show(entries) {
      entries.forEach(e => { if (!open.includes(e)) open.push(e); });
      comparing = entries.length > 1;
      active = entries.length === 1 ? entries[0] : null;
      if (comparing) setCompared(entries); else save();
      draw();
    },
  };
}
