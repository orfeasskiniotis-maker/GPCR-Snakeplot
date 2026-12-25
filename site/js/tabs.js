// The row of GPCR tabs at the top of the page.
//
// Each open receptor is one tab. Clicking a tab only changes the address hash
// (#adrb2_human); main.js listens for that and draws the receptor. The list of
// open tabs is kept in sessionStorage, so a page reload keeps your tabs while
// opening the site fresh starts from DEFAULT_TABS.

export const DEFAULT_TABS = ['adrb2_human', 'drd2_human'];   // the first one is the opening page
const KEY = 'gpcr-tabs';

// known: Map(entry name -> index row), used to drop names that do not exist.
export function createTabs(el, known, { onCompare }) {
  let open = read();
  let shown = { active: null, partner: null, comparing: false };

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
  const nameOf = entry => known.get(entry).gene || entry;

  function draw() {
    const { active, partner, comparing } = shown;
    el.replaceChildren(...open.map(entry => {
      const role = entry === active ? 'a' : comparing && entry === partner ? 'b' : '';
      const tab = node('div', `tab${entry === active ? ' active' : ''}`, '');

      const link = node('a', 'tab-link', nameOf(entry), known.get(entry).name);
      link.href = `#${entry}`;
      if (entry === active) link.setAttribute('aria-current', 'page');
      if (comparing && role) link.prepend(node('span', `tab-dot ${role}`, ''));   // blue / orange, as in the plots
      tab.append(link);

      // Two receptors can only be compared within a class: they share a template.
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
    const add = node('a', `tab-add${active ? '' : ' active'}`, '+ Add GPCR', 'Choose from all receptors');
    add.href = '#all';
    el.append(add);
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
