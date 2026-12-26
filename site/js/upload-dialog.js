// The "Upload structure" window. It reads the chosen files in the browser, suggests which
// GPCR each one is, and lets the user confirm or change that before adding them.
import { createPicker } from './picker.js';
import { escape } from './index-page.js';
import { parseStructure, FileProblem } from './structure-file.js';
import { rankReceptors } from './align.js';
import { matchChain, buildRecord } from './uploads.js';

const MAX_MB = 100;
const MIN_WORDS = 15;   // 5-letter words a chain must share with a GPCR to suggest it (unrelated proteins share 0-4)
const MIN_TM = 40;      // helix residues needed to place a structure

// rows: the receptor index. loadReceptor(entry), loadSequences(), loadCas(entry): data from this site.
// onAdd([{entry, chain, name, text}], remember): the user pressed Add.
export function createUploadDialog({ rows, loadReceptor, loadSequences, loadCas, onAdd }) {
  const known = new Map(rows.map(r => [r.entry, r]));
  const gene = entry => known.get(entry).gene || entry;
  const dialog = document.createElement('dialog');
  dialog.className = 'upload-dialog';
  dialog.setAttribute('aria-labelledby', 'upload-title');
  dialog.innerHTML = `
    <form method="dialog">
      <h2 id="upload-title">Upload structures</h2>
      <p class="upload-private">Your files are read inside this browser and are never sent anywhere.</p>
      <label class="upload-drop"><input type="file" multiple accept=".pdb,.ent,.cif,.mmcif,.gz">
        <span><b>Choose files</b> or drop them here</span><small>PDB or mmCIF, one or more</small></label>
      <div class="upload-rows"></div>
      <label class="upload-remember"><input type="checkbox"> <span><b>Remember on this computer</b><br>
        Saves the files in this browser, so they are still here after you close or refresh the page. Anyone who uses
        this browser profile can open them. Without it, they are forgotten when the page closes.</span></label>
      <div class="upload-buttons"><button type="button" data-do="cancel">Cancel</button>
        <button type="button" data-do="add" class="primary" disabled>Add</button></div>
      <p class="upload-error" role="alert"></p>
    </form>`;
  document.body.append(dialog);
  const $ = q => dialog.querySelector(q);
  const input = $('input[type=file]'), list = $('.upload-rows'), remember = $('.upload-remember input'), addButton = $('[data-do=add]');
  let items = [];   // { name, text, structure, chain, entry, match, el, problem }

  function refresh() {
    const ready = items.filter(i => i.match && !i.problem);
    addButton.disabled = !ready.length || items.some(i => i.busy);
    addButton.textContent = ready.length > 1 ? `Add ${ready.length} structures` : 'Add structure';
    $('.upload-remember').hidden = $('.upload-buttons').hidden = !items.length;
    $('.upload-error').textContent = '';
  }

  async function read(file) {
    if (file.size > MAX_MB * 1e6) throw new FileProblem(`This file is larger than ${MAX_MB} MB.`);
    if (/\.bcif(\.gz)?$/i.test(file.name)) throw new FileProblem('BinaryCIF is not supported. Save it as mmCIF or PDB.');
    if (!/\.gz$/i.test(file.name)) return file.text();
    try { return await new Response(file.stream().pipeThrough(new DecompressionStream('gzip'))).text(); }
    catch { throw new FileProblem('This .gz file cannot be unpacked.'); }
  }

  async function addFiles(files) {
    for (const file of files) {
      const item = { name: file.name.replace(/\.gz$/i, '').replace(/\.(pdb|ent|cif|mmcif)$/i, ''), busy: true };
      item.el = document.createElement('div');
      item.el.className = 'upload-row';
      item.el.innerHTML = `<div class="upload-head"><b>${escape(file.name)}</b><button type="button" class="upload-x" aria-label="Leave out ${escape(file.name)}">×</button></div>
        <p class="upload-match">Reading…</p>`;
      item.el.querySelector('.upload-x').addEventListener('click', () => {
        items = items.filter(i => i !== item); item.el.remove(); refresh();
      });
      items.push(item); list.append(item.el); refresh();
      try {
        item.text = await read(file);
        const sequences = await loadSequences();
        await new Promise(r => setTimeout(r));   // let the page draw "Reading…" first
        item.structure = parseStructure(item.text);
        if (!item.structure.chains.length) throw new FileProblem('No protein chain found in this file.');
        // The best GPCR for every chain. The chain that looks most like a GPCR is suggested.
        item.suggested = new Map(item.structure.chains.map(c => {
          const [best] = rankReceptors(c, sequences);
          return [c.id, best?.shared >= MIN_WORDS ? best : null];
        }));
        const byScore = [...item.structure.chains].sort((a, b) =>
          (item.suggested.get(b.id)?.shared || 0) - (item.suggested.get(a.id)?.shared || 0) || b.residues.length - a.residues.length);
        item.chain = byScore[0].id;
        item.entry = item.suggested.get(item.chain)?.entry || null;
        drawRow(item);
        await rematch(item);
      } catch (e) { fail(item, e); }
      item.busy = false; refresh();
    }
  }
  function fail(item, e) {
    item.problem = true;
    if (!(e instanceof FileProblem)) console.error(e);
    const p = item.el.querySelector('.upload-match');
    p.className = 'upload-match bad';
    p.textContent = e instanceof FileProblem ? e.message : 'This file could not be read.';
  }

  function drawRow(item) {
    const fields = document.createElement('div');
    fields.className = 'upload-fields';
    fields.innerHTML = `<label>Name <input type="text" maxlength="60"></label>
      <div class="upload-gpcr"><span>GPCR</span><div></div></div><label>Chain <select></select></label>`;
    const name = fields.querySelector('input'), select = fields.querySelector('select');
    name.value = item.name;
    name.addEventListener('input', () => { item.name = name.value; });
    select.append(...item.structure.chains.map(c => {
      const s = item.suggested.get(c.id);
      return new Option(`${c.id} (${s ? gene(s.entry) : `${c.residues.length} residues`})`, c.id, false, c.id === item.chain);
    }));
    select.addEventListener('change', () => {
      item.chain = select.value;
      item.entry = item.suggested.get(item.chain)?.entry || item.entry;
      rematch(item);
    });
    item.picker = createPicker(fields.querySelector('.upload-gpcr div'), {
      label: 'Which GPCR is this?', rows: () => rows, tag: r => `Class ${r.class}`,
      onPick: entry => { item.entry = entry; rematch(item); },
    });
    item.el.querySelector('.upload-head').after(fields);
  }

  // Compare the chosen chain with the chosen GPCR and say how well they fit.
  async function rematch(item) {
    const p = item.el.querySelector('.upload-match');
    item.match = null; item.problem = false;
    item.picker.setLabel(item.entry ? `<b>${escape(gene(item.entry))}</b> ${escape(known.get(item.entry).name)}` : 'Choose a GPCR');
    p.className = 'upload-match';
    if (!item.entry) { p.classList.add('bad'); p.textContent = 'No GPCR in the list looks like this chain. Choose one, or another chain.'; refresh(); return; }
    const { entry, chain } = item;
    const base = await loadReceptor(entry);
    if (item.entry !== entry || item.chain !== chain) return;   // changed again meanwhile
    const m = matchChain(item.structure.chains.find(c => c.id === chain), base);
    const percent = m.aligned ? Math.floor(100 * m.identical / m.aligned) : 0;
    if (m.tm < MIN_TM || percent < 40) {
      p.classList.add('bad');
      p.textContent = `Chain ${chain} does not match ${gene(entry)}: ${m.aligned ? `only ${m.aligned} residues line up, ${percent}% of them identical` : 'nothing lines up'}.`;
      refresh(); return;
    }
    item.match = m;
    const suggested = item.suggested.get(chain)?.entry === entry;
    p.classList.add(percent >= 90 ? 'good' : 'fair');
    p.textContent = `${suggested ? 'Best match' : 'Your choice'}: ${m.aligned} residues line up with ${gene(entry)}, ${percent}% identical` +
      (m.differences.length ? `, ${m.differences.length} differ${m.differences.length === 1 ? 's' : ''}` : '') + '.' +
      (percent < 95 && percent >= 40 ? ' It may be from another species, or a related receptor.' : '');
    refresh();
  }

  input.addEventListener('change', () => { addFiles([...input.files]); input.value = ''; });
  dialog.addEventListener('click', e => { if (e.target.dataset?.do === 'cancel') dialog.close(); });
  dialog.addEventListener('close', () => { items = []; list.replaceChildren(); remember.checked = false; });
  $('form').addEventListener('submit', e => e.preventDefault());   // Enter in a text box must not close the window
  addButton.addEventListener('click', async () => {
    addButton.disabled = true;
    const ready = items.filter(i => i.match && !i.problem);
    // Build each one now, so a file that cannot be placed is reported here and not later.
    for (const i of ready) {
      try { buildRecord({ id: 'test', chain: i.chain, name: i.name, text: i.text }, await loadReceptor(i.entry), await loadCas(i.entry)); }
      catch (e) { fail(i, e); refresh(); return; }
    }
    const chosen = ready.map(i => ({ entry: i.entry, chain: i.chain, name: i.name.trim() || 'My structure', text: i.text }));
    const keep = remember.checked;
    dialog.close();
    onAdd(chosen, keep);
  });

  // Dropping a file anywhere on the page opens the window. (Without this the browser would
  // leave the page to open the file, and forget the structures uploaded so far.)
  const hasFiles = e => [...(e.dataTransfer?.types || [])].includes('Files');
  addEventListener('dragover', e => { if (hasFiles(e)) { e.preventDefault(); dialog.classList.add('dragging'); } });
  addEventListener('dragleave', e => { if (!e.relatedTarget) dialog.classList.remove('dragging'); });
  addEventListener('drop', e => {
    if (!hasFiles(e)) return;
    e.preventDefault();
    dialog.classList.remove('dragging');
    open(); addFiles([...e.dataTransfer.files]);
  });

  function open() { if (!dialog.open) { dialog.showModal(); refresh(); } }
  return { open };
}
