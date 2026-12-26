// The "Structure" pull-down next to the receptor's name: its AlphaFold model and the user's own
// structures of it. Pick one to show it, tick Compare to put it next to what is on screen.
// In a comparison it lists the structures of every GPCR being compared.
import { escape } from './index-page.js';
import { entryOf, fileOf, keyFor } from './keys.js';

// nameOf(entry): gene name. onUpload(): open the upload window. onDelete(key): after a file is deleted.
export function createStructureMenu(wrap, { uploads, tabs, nameOf, onUpload, onDelete }) {
  let keys = [];   // what is on screen
  wrap.className = 'structure-menu';
  wrap.innerHTML = `<button type="button" class="structure-button" aria-expanded="false"></button>
    <div class="structure-panel" hidden></div>`;
  const button = wrap.querySelector('button'), panel = wrap.querySelector('.structure-panel');

  function row(key) {
    const file = uploads.get(fileOf(key)), id = file?.id;
    const on = keys.includes(key), compared = tabs.isCompared(key);
    const div = document.createElement('div');
    div.className = `structure-row${on ? ' on' : ''}`;
    div.innerHTML = `<a href="#${key}"${on ? ' aria-current="true"' : ''}><b>${escape(file ? file.name : 'AlphaFold model')}</b>
      <small>${file ? `Your file, chain ${escape(file.chain)}` : 'Predicted structure'}</small></a>`;
    const tick = (label, checked, title, action, disabled) => {
      const b = document.createElement('button');
      b.type = 'button';
      b.className = `tick${checked ? ' on' : ''}`;
      b.textContent = label; b.title = title;
      b.setAttribute('aria-pressed', String(checked));
      if (disabled) b.setAttribute('aria-disabled', 'true'); else b.addEventListener('click', action);
      div.append(b);
    };
    if (compared || !tabs.base.includes(key)) {
      const why = compared ? '' : tabs.blockedBecause(key);
      tick('Compare', compared, why || (compared ? 'Take it out of the comparison' : 'Compare it with what is on screen'), () => tabs.toggleCompare(key), !!why);
    }
    if (file) {
      tick('Remember', file.remember, file.remember ? 'Saved in this browser. Untick to remove the saved copy.'
        : 'Save it in this browser, so it is still here after you close or refresh the page', async () => {
        const ok = await uploads.remember(id, !file.remember);
        if (!ok) note('This browser does not allow saving files here (private window, or storage is full).');
      });
      const del = document.createElement('button');
      del.type = 'button'; del.className = 'structure-delete'; del.textContent = 'Delete';
      del.title = 'Remove it from this page and from this browser';
      del.addEventListener('click', async () => {
        if (del.dataset.sure) {
          if (await uploads.remove(id)) onDelete(key);
          else note('The copy saved in this browser could not be deleted. Try again, or clear this site\'s data in the browser settings.');
          return;
        }
        del.dataset.sure = '1'; del.textContent = 'Delete?';   // a second click confirms
        setTimeout(() => { delete del.dataset.sure; del.textContent = 'Delete'; }, 4000);
      });
      div.append(del);
    }
    return div;
  }
  function note(text) {
    const p = document.createElement('p');
    p.className = 'structure-note'; p.setAttribute('role', 'alert'); p.textContent = text;
    panel.append(p);
  }

  function draw() {
    if (!keys.length) return;
    const focused = [...panel.querySelectorAll('a, button')].indexOf(document.activeElement);
    const entries = [...new Set(keys.map(entryOf))];
    const label = keys.length > 1 ? `${keys.length} compared` : fileOf(keys[0]) ? uploads.get(fileOf(keys[0]))?.name || '' : 'AlphaFold model';
    button.innerHTML = `<span>Structure</span> <b>${escape(label)}</b><span class="picker-arrow" aria-hidden="true">▾</span>`;
    panel.replaceChildren(...entries.flatMap(entry => {
      const rows = [entry, ...uploads.forEntry(entry).map(f => keyFor(entry, f.id))].map(row);
      if (entries.length < 2) return rows;
      const head = document.createElement('div');
      head.className = 'picker-family'; head.textContent = nameOf(entry);
      return [head, ...rows];
    }));
    const up = document.createElement('button');
    up.type = 'button'; up.className = 'structure-upload'; up.textContent = '+ Upload structure';
    up.addEventListener('click', () => { toggle(false); onUpload(); });
    panel.append(up);
    if (focused >= 0) panel.querySelectorAll('a, button')[focused]?.focus();   // stay on the button just pressed
  }
  function toggle(on) {
    panel.hidden = !on;
    button.setAttribute('aria-expanded', String(on));
    if (!on) return;
    draw();
    panel.style.left = '0px';
    const over = panel.getBoundingClientRect().right - (document.documentElement.clientWidth - 8);
    if (over > 0) panel.style.left = `${-over}px`;
  }
  button.addEventListener('click', () => toggle(panel.hidden));
  panel.addEventListener('click', e => { if (e.target.closest('a')) toggle(false); });
  wrap.addEventListener('keydown', e => { if (e.key === 'Escape' && !panel.hidden) { toggle(false); button.focus(); } });
  document.addEventListener('pointerdown', e => { if (!wrap.contains(e.target)) toggle(false); });
  uploads.onChange(draw);
  return { show(list) { keys = list; draw(); } };
}
