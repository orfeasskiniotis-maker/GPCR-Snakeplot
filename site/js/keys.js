// A key names one structure of one GPCR. It is what the address, the tabs and a
// comparison are made of:
//   adrb2_human         its AlphaFold model
//   adrb2_human~k3x9q   a structure the user uploaded, by its random id
// The address must never say anything about an uploaded file (addresses end up in
// the browser history and in shared links), so the id is random, not the file's name.
export const entryOf = key => key.split('~')[0];
export const fileOf = key => key.split('~')[1] || null;
export const keyFor = (entry, id) => (id ? `${entry}~${id}` : entry);
