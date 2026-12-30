// Highlights and motifs in the address, so that they survive a refresh and travel with a link:
//   #adrb2_human?hl=e6375a:3x50,6x48-6x52!6x50;2a9d8f:ECL2&motifs=dry,ss
// hl: the highlight groups, each a colour and its tokens as typed (selection.js), and after "!" those
// taken out again. A residue without a generic number is written with its receptor: adrb2_human.K235.
//
// The address must never say anything about an uploaded file (keys.js). Tokens only hold residues,
// numbers and GPCR names, so nothing of the file gets in.
import { parseSelection } from './selection.js';

const MOST = 50;   // groups read from an address

const write = t => (t.kind === 'residue' ? `${t.entry}.${t.raw.split(' ').at(-1)}` : t.raw.replace(/×/g, 'x').replace(/[‐-―−]/g, '-'));
const list = tokens => tokens.map(write).join(',');

// The part of the address after "?", or ''.
export function writeState(groups, motifs) {
  const parts = [];
  if (groups.length) parts.push(`hl=${groups.map(g => `${g.color.slice(1)}:${list(g.tokens)}${g.removed.length ? `!${list(g.removed)}` : ''}`).join(';')}`);
  if (motifs.size) parts.push(`motifs=${[...motifs].join(',')}`);
  return parts.join('&');
}

// The reverse: { groups: [{ color, tokens, removed }], motifs: Set }. Whatever is not understood is left out:
// anyone can write an address. geneOf(entry): the gene of a GPCR, null if there is none. several: is it a comparison?
export function readState(text, { geneOf, several }) {
  let decoded = text;
  try { decoded = decodeURIComponent(text); } catch { /* a stray %: take it as it is */ }
  const fields = new Map(decoded.split('&').map(f => [f.split('=')[0], f.slice(f.indexOf('=') + 1)]));
  const read = tokens => (tokens || '').split(',').filter(Boolean).flatMap(raw => {
    const m = raw.match(/^([a-z0-9]+_human)\.([A-Z])(\d+)$/);
    if (!m) return parseSelection(raw).filter(t => t.kind !== 'bad');
    const gene = geneOf(m[1]);
    return gene ? [{ raw: `${several ? `${gene} ` : ''}${m[2]}${m[3]}`, kind: 'residue', entry: m[1], seq: +m[3] }] : [];
  });
  const groups = (fields.get('hl') || '').split(';').slice(0, MOST).flatMap(g => {
    const m = g.match(/^([0-9a-f]{6}):([^!]+)(?:!(.*))?$/i);
    const tokens = m ? read(m[2]) : [];
    return tokens.length ? [{ color: `#${m[1].toLowerCase()}`, tokens, removed: read(m[3]) }] : [];
  });
  return { groups, motifs: new Set((fields.get('motifs') || '').split(',').filter(id => /^[a-z0-9]+$/.test(id))) };
}
