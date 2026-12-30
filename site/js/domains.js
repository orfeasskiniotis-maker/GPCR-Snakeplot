// Folded domains in the loops and ends of a receptor (rec.domains, made by pipeline/domains.py), and their colours.

// One colour per kind of domain, so that a GAIN-B looks the same on every GPCR. Domains that
// occur in the same GPCR have clearly different ones.
const COLORS = {
  'GAIN-B': '#4676cf', 'GAIN-A': '#2a9d8f', HormR: '#e08a2e', HBD: '#e08a2e',
  VFT: '#3f9a5a', CRD: '#d9662b', LRR: '#7a58c7', 'Ig-like': '#c2549a', 'EGF-like': '#c2549a', TSP: '#a8872a',
  CUB: '#c0504d', 'CUB-like': '#c0504d', PTX: '#8a63c9', SEA: '#a8872a', OLF: '#8a63c9', Lectin: '#c0504d',
  'C-lectin': '#c0504d', LDLa: '#c0504d', Sushi: '#8a63c9', PLL: '#8a63c9', Cache: '#8a63c9', 'Coiled coil': '#4676cf',
  Domain: '#6f7f95',
};
export const NO_DOMAIN = { fill: '#f2f3f5', edge: '#aab2bf' };

// Give each domain its colour, and each residue in one a link to it. Uploaded structures copy the
// residues of their GPCR, so they have the same domains.
export function addDomains(rec) {
  if (rec.domainsAdded) return rec;
  rec.domainsAdded = true;
  rec.domains ??= [];
  const all = new Map(rec.residues.map(r => [r.seq, r]));
  rec.domains.forEach(d => {
    const [, kind, number] = d.label.match(/^(.*?)(?: (\d+))?$/);
    const color = d3.lab(COLORS[kind] || COLORS.Domain);
    if (number % 2 === 0) color.l += 18;   // the second, fourth... of a kind is lighter, to tell neighbours apart
    d.color = color.formatHex();
    d.id = `${rec.entry_name}/${d.label}`;
    d.segments.forEach(([a, b], piece) => { for (let i = a; i <= b; i++) Object.assign(all.get(i), { domain: d, piece }); });
  });
  return rec;
}

export const domainRange = d => d.segments.map(([a, b]) => `${a}–${b}`).join(' and ');
export const domainSources = d => d.sources.map(s => (s === 'AlphaFold PAE' ? 'AlphaFold’s predicted aligned error' : s)).join(', ');
