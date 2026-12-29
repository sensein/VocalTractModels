/* WAV and ZIP writers without dependencies. ZIP files are compressed where the browser can do it. */
export function wav(channels, fs) {               // 32-bit float
  const n = channels[0].length, c = channels.length, b = new ArrayBuffer(58 + n * c * 4), v = new DataView(b), s = (o, t) => { for (let i = 0; i < t.length; i++) v.setUint8(o + i, t.charCodeAt(i)); };
  s(0, 'RIFF'); v.setUint32(4, b.byteLength - 8, true); s(8, 'WAVEfmt '); v.setUint32(16, 18, true); v.setUint16(20, 3, true); v.setUint16(22, c, true);
  v.setUint32(24, fs, true); v.setUint32(28, fs * c * 4, true); v.setUint16(32, c * 4, true); v.setUint16(34, 32, true); v.setUint16(36, 0, true);
  s(38, 'fact'); v.setUint32(42, 4, true); v.setUint32(46, n, true); s(50, 'data'); v.setUint32(54, n * c * 4, true);
  const f = new Float32Array(n * c); for (let k = 0; k < c; k++) for (let i = 0; i < n; i++) f[i * c + k] = channels[k][i];
  new Uint8Array(b).set(new Uint8Array(f.buffer), 58); return new Uint8Array(b);      // WAV and all current devices are little-endian
}
const CRC = new Uint32Array(256); for (let i = 0; i < 256; i++) { let c = i; for (let k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; CRC[i] = c; }
export function crc32(u) { let c = 0xFFFFFFFF; for (let i = 0; i < u.length; i++) c = CRC[(c ^ u[i]) & 255] ^ (c >>> 8); return (c ^ 0xFFFFFFFF) >>> 0; }
async function deflate(u) { if (typeof CompressionStream === 'undefined' || u.length < 200) return u; const c = new Uint8Array(await new Response(new Blob([u]).stream().pipeThrough(new CompressionStream('deflate-raw'))).arrayBuffer()); return c.length < u.length ? c : u; }
/* files: [[name, string or Uint8Array], ...]; returns the parts of a ZIP file. */
export async function zip(files, when = new Date()) {
  const enc = new TextEncoder(), parts = [], dir = []; let at = 0;
  const time = when.getHours() << 11 | when.getMinutes() << 5 | when.getSeconds() >> 1, date = (when.getFullYear() - 1980) << 9 | (when.getMonth() + 1) << 5 | when.getDate();
  for (const [name, body] of files) {
    const raw = typeof body === 'string' ? enc.encode(body) : body, u = await deflate(raw), method = u === raw ? 0 : 8, n = enc.encode(name), crc = crc32(raw), h = new DataView(new ArrayBuffer(30));
    h.setUint32(0, 0x04034b50, true); h.setUint16(4, 20, true); h.setUint16(6, 0x0800, true); h.setUint16(10, time, true); h.setUint16(12, date, true); h.setUint32(14, crc, true); h.setUint16(8, method, true); h.setUint32(18, u.length, true); h.setUint32(22, raw.length, true); h.setUint16(26, n.length, true);
    const c = new DataView(new ArrayBuffer(46)); c.setUint32(0, 0x02014b50, true); c.setUint16(4, 20, true); c.setUint16(6, 20, true); c.setUint16(8, 0x0800, true); c.setUint16(12, time, true); c.setUint16(14, date, true); c.setUint32(16, crc, true); c.setUint16(10, method, true); c.setUint32(20, u.length, true); c.setUint32(24, raw.length, true); c.setUint16(28, n.length, true); c.setUint32(42, at, true);
    parts.push(new Uint8Array(h.buffer), n, u); dir.push(new Uint8Array(c.buffer), n); at += 30 + n.length + u.length;
  }
  if (at > 0xFFFFFFFF) throw new Error('The session is larger than 4 GB, which this ZIP writer does not support.');
  const size = dir.reduce((s, u) => s + u.length, 0), e = new DataView(new ArrayBuffer(22)); e.setUint32(0, 0x06054b50, true); e.setUint16(8, files.length, true); e.setUint16(10, files.length, true); e.setUint32(12, size, true); e.setUint32(16, at, true);
  return [...parts, ...dir, new Uint8Array(e.buffer)];
}
/* Tab-separated table; missing values are n/a, as in BIDS tabular files. */
export function tsv(cols, rows) {
  const f = v => v === null || v === undefined || (typeof v === 'number' && !Number.isFinite(v)) ? 'n/a' : typeof v === 'number' ? String(Math.round(v * 1e6) / 1e6) : String(v).replace(/[\t\r\n]+/g, ' ');
  return cols.join('\t') + '\n' + rows.map(r => r.map(f).join('\t')).join('\n') + '\n';
}
