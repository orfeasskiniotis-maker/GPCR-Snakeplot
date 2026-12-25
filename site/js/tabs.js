// The row of GPCR tabs at the top of the page.
//
// Each open receptor is one tab. After the tabs come two searchable pull-downs
// (picker.js): "+ Add GPCR" opens a receptor in a new tab, "Compare with" shows
// one next to the current receptor. Clicking a tab only changes the address hash
// (#adrb2_human); main.js listens for that and draws the receptor. The list of
// open tabs is kept in sessionStorage, so a page reload keeps your tabs while
// opening the site fresh starts from DEFAULT_TABS.

import { createPicker } from './picker.js';
import { escape } from './index-page.js';

export const DEFAULT_TABS = ['adrb2_human', 'drd2_human'];   // the first one is the opening page
const KEY = 'gpcr-tabs';

// known: Map(entry name -> index row), used to drop names that do not exist.
export function createTabs(el, known, { onCompare }) {
  let open = read();
  let shown = { active: null, partner: null, comparing: false };
  const all = [...known.values()];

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

  // Two receptors can only be compared within a class: they share a template.
  const classOf = entry => known.get(entry).class;
  const comparePicker = createPicker(compareWrap, {
    label: 'Compare with a GPCR',
    rows: () => all.filter(r => r.class === classOf(shown.active) && r.entry !== shown.active),
    tag: r => (open.includes(r.entry) ? 'open' : ''),
    blocked: () => all.filter(r => r.class !== classOf(shown.active) || r.entry === shown.active),
    note: r => (r.entry === shown.active ? `${nameOf(r.entry)} is the one you are viewing.`
      : `${nameOf(r.entry)} is Class ${r.class}. ${nameOf(shown.active)} is Class ${classOf(shown.active)}, and only GPCRs of the same class can be compared.`),
    onPick: onCompare,
  });

  function read() {
    let saved = null;
    try { saved = JSON.parse(sessionStorage.getItem(KEY)); } catch { /* storage blocked: use the defaults */ }
    const valid = Array.isArray(saved) ? saved.filter(e => known.has(e)) : [];
    return valid.length ? valid : DEFAULT_TABS.filter(e => known.has(e));
  }
  function save() {
    try { sessionStorage.setItem(KEY, JSON.stringify(open)); } catch { /* tabs still work, just not after a reload */ }
  }

  function node(tag, className, text, title) {
    const n = document.createElement(tag);
    n.className = className;
    n.textContent = text;
    if (title) n.title = title;
    return n;
  }
  function nameOf(entry) { return known.get(entry).gene || entry; }

  function draw() {
    const { active, partner, comparing } = shown;
    strip.replaceChildren(...open.map(entry => {
      const role = entry === active ? 'a' : comparing && entry === partner ? 'b' : '';
      const tab = node('div', `tab${entry === active ? ' active' : ''}`, '');

      const link = node('a', 'tab-link', nameOf(entry), known.get(entry).name);
      link.href = `#${entry}`;
      if (entry === active) link.setAttribute('aria-current', 'page');
      if (comparing && role) link.prepend(node('span', `tab-dot ${role}`, ''));   // blue / orange, as in the plots
      tab.append(link);

      if (active && !role && known.get(entry).class === known.get(active).class) {
        const vs = node('button', 'tab-vs', 'vs', `Compare ${nameOf(active)} with ${nameOf(entry)}`);
        vs.setAttribute('aria-label', vs.title);
        vs.addEventListener('click', () => onCompare(entry));
        tab.append(vs);
      }
      if (open.length > 1) {
        const close = node('button', 'tab-close', '×', `Close ${nameOf(entry)}`);
        close.setAttribute('aria-label', close.title);
        close.addEventListener('click', () => remove(entry));
        tab.append(close);
      }
      return tab;
    }));
    addWrap.classList.toggle('active', !active);   // the full list belongs to "+ Add GPCR"
    compareWrap.hidden = !active;
    comparePicker.setLabel(comparing
      ? `<span class="tab-dot b"></span>Compared with ${escape(nameOf(partner))}` : 'Compare with…');
  }

  function remove(entry) {
    const i = open.indexOf(entry);
    open = open.filter(e => e !== entry);
    save();
    if (entry === shown.active) location.hash = open[Math.min(i, open.length - 1)];
    else draw();
  }

  return {
    get open() { return [...open]; },
    // Redraw for what is on screen. active = null means the receptor list is showing.
    show(active, partner = null, comparing = false) {
      if (active && !open.includes(active)) { open.push(active); save(); }
      shown = { active, partner, comparing };
      draw();
    },
  };
}
