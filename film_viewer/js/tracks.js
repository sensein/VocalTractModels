/* One row per signal on a shared time axis. Rows are canvases; the cursor is one element over all of them. */
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
let INK = {};
function readInk() { const probe = document.createElement('i'); document.body.append(probe); const c = n => { probe.style.color = `var(${n})`; return getComputedStyle(probe).color; }; INK = { film: c('--film'), sound: c('--sound'), model: c('--model'), ink: c('--ink'), soft: c('--soft'), grid: c('--grid'), bg: c('--bg'), band: c('--band'), dark: getComputedStyle(probe).colorScheme === 'dark' || matchMedia('(prefers-color-scheme:dark)').matches && document.documentElement.dataset.theme !== 'light' || document.documentElement.dataset.theme === 'dark' }; probe.remove(); }

function valueAt(s, t) { if (!s) return null; const i = Math.round((t - s.t0) / s.dt); return i >= 0 && i < s.v.length ? s.v[i] : null; }

function paint(cv, h) { const w = cv.clientWidth, d = Math.min(devicePixelRatio || 1, 2.5); if (cv.width !== Math.round(w * d) || cv.height !== Math.round(h * d)) { cv.width = Math.round(w * d); cv.height = Math.round(h * d); } const g = cv.getContext('2d'); g.setTransform(d, 0, 0, d, 0, 0); g.clearRect(0, 0, w, h); return [g, w]; }

function drawRow(row, st) {
  const { sig, cv, h } = row, [g, W] = paint(cv, h); if (!W) return; const [a, b] = st.view, X = t => (t - a) / (b - a) * W, u = st.u;
  if (st.band) { g.fillStyle = INK.band; g.fillRect(X(st.band[0]), 0, X(st.band[1]) - X(st.band[0]), h); }
  if (st.lines && sig.kind !== 'marks') for (const e of u.events) if (KEYEV[e.event] && e.t >= a && e.t <= b) { g.strokeStyle = INK.grid; g.lineWidth = 1; g.beginPath(); g.moveTo(X(e.t), 0); g.lineTo(X(e.t), h); g.stroke(); }
  if (sig.kind === 'spec') return spec(g, W, h, st, X);
  if (sig.kind === 'marks') return marks(g, W, h, st, X);
  const Y = v => h - 5 - (v - sig.lo) / (sig.hi - sig.lo) * (h - 10);
  g.strokeStyle = INK.grid; g.lineWidth = 1; g.beginPath(); const y0 = Math.round(Y(Math.max(sig.lo, 0) === 0 ? 0 : sig.lo)) + .5; g.moveTo(0, y0); g.lineTo(W, y0); g.stroke();
  const M = [st.A, st.B].map(k => k && u.model && u.model[k]), V = u.model && u.model.voice, src = k => sig.model && (sig.g === 'voice' && sig.id !== 'oral' || sig.id === 'F0' ? k === 0 && V && sig.model({ voice: V }) : sig.id === 'oral' ? k === 0 && u.model && u.model.whole && sig.model({ whole: u.model.whole }) : M[k] && sig.model(M[k]));
  row.series = [];
  if (sig.get) for (const s of sig.get(u)) { curve(g, s, X, Y, INK[sig.src], { dots: s.frames && W / (b - a) / 30 > 5, dash: s.dotted ? [1.5, 4] : null }); row.series.push(s); }
  row.model = [0, 1].map(src);
  if (st.showModel || sig.own) row.model.forEach((s, k) => { if (s) curve(g, s, X, Y, INK.model, { w: sig.own ? 2 : 1.5, dash: k ? [5, 4] : null, area: sig.solid && !k ? h - 5 : 0 }); });
  g.fillStyle = INK.soft; g.font = '10.5px "Source Sans 3", system-ui, sans-serif'; g.textAlign = 'right'; g.textBaseline = 'top'; g.fillText(tick(sig.hi, sig), W - 3, 2); if (h > 40) { g.textBaseline = 'bottom'; g.fillText(tick(sig.lo, sig), W - 3, h - 1); }
}
const tick = (v, s) => s.d === 2 ? v.toFixed(1) : String(v);
const KEYEV = { closure: 1, release: 1, 'voicing onset': 1, 'nasal closure': 1, 'nasal release': 1, constriction: 1 };
function curve(g, s, X, Y, c, o) {
  g.strokeStyle = g.fillStyle = c; g.lineWidth = o.w || 2.4; g.lineJoin = g.lineCap = 'round'; g.setLineDash(o.dash || []); let open = 0, x0 = 0; g.beginPath();
  s.v.forEach((v, i) => { if (v == null) { open = 0; return; } const x = X(s.t0 + i * s.dt), y = Y(v); open ? g.lineTo(x, y) : g.moveTo(x, y); open = 1; }); g.stroke(); g.setLineDash([]);
  if (o.area) { g.globalAlpha = .55; g.beginPath(); let on = 0; s.v.forEach((v, i) => { const x = X(s.t0 + i * s.dt); if (!on) { g.moveTo(x, o.area); on = 1; } g.lineTo(x, Y(v || 0)); x0 = x; }); g.lineTo(x0, o.area); g.fill(); g.globalAlpha = 1; }
  if (o.dots) s.v.forEach((v, i) => { if (v != null) { g.beginPath(); g.arc(X(s.t0 + i * s.dt), Y(v), 2.6, 0, 7); g.fill(); } });
}
function spec(g, W, h, st, X) {
  const S = st.spec, u = st.u, Y = f => h - f / 5000 * h;
  if (S) {
    if (S.dark !== INK.dark || !S.cv) { const c = S.cv = document.createElement('canvas'); c.width = S.W; c.height = S.H; const q = c.getContext('2d'), im = q.createImageData(S.W, S.H), on = INK.dark ? 1 : 0; for (let y = 0; y < S.H; y++) for (let x = 0; x < S.W; x++) { const v = S.p[(S.H - 1 - y) * S.W + x] / 255, i = 4 * (y * S.W + x), k = on ? 25 + 205 * v : 255 - 225 * v; im.data[i] = im.data[i + 1] = im.data[i + 2] = k; im.data[i + 3] = 255; } q.putImageData(im, 0, 0); S.dark = INK.dark; }
    const x0 = (st.view[0] - u.t0) / HOP, x1 = (st.view[1] - u.t0) / HOP; g.imageSmoothingEnabled = true; g.drawImage(S.cv, x0, 0, x1 - x0, S.H, 0, 0, W, h);
    if (st.band) { g.fillStyle = INK.band; g.fillRect(X(st.band[0]), 0, X(st.band[1]) - X(st.band[0]), h); }
  } else { g.fillStyle = INK.soft; g.font = '13px "Source Sans 3", system-ui, sans-serif'; g.textAlign = 'left'; g.textBaseline = 'top'; g.fillText(st.soundNote, 8, 8); }
  const M = st.showModel && st.A && u.model && u.model[st.A] && u.model[st.A].F, m = M && u.model[st.A];
  ['F1', 'F2', 'F3'].forEach(k => { const s = { ...u.sound, v: u.sound[k] }; halo(g, s, X, Y, S ? INK.bg : 'transparent'); curve(g, s, X, Y, INK.sound, {}); if (M) curve(g, { t0: m.t0, dt: m.dt, v: masked(M[k], m, u) }, X, Y, INK.model, { w: 1.5, dash: [5, 4] }); });
  g.font = '600 12px "Source Sans 3", system-ui, sans-serif'; g.textAlign = 'left'; g.textBaseline = 'middle';
  ['F1', 'F2', 'F3'].forEach(k => { const v = u.sound[k]; for (let i = 0; i < v.length; i++) { const t = u.sound.t0 + i * u.sound.dt; if (v[i] && t >= st.view[0]) { const x = X(t); if (x > W - 30) break; g.lineWidth = 4; g.strokeStyle = INK.bg; g.strokeText(k, x + 2, Y(v[i]) - 10); g.fillStyle = INK.ink; g.fillText(k, x + 2, Y(v[i]) - 10); break; } } });
  g.fillStyle = INK.soft; g.font = '10.5px "Source Sans 3", system-ui, sans-serif'; g.textAlign = 'right'; for (const f of [1000, 2000, 3000, 4000]) { g.lineWidth = 3; g.strokeStyle = INK.bg; g.strokeText(f / 1000, W - 3, Y(f)); g.fillText(f / 1000, W - 3, Y(f)); }
}
const OPEN = 'iɪɛæɑʊuəʌɔaoɚwjl';
function masked(v, m, u) { return v.map((x, i) => { const t = m.t0 + i * m.dt; return u.phones.some(p => t >= p.a && t <= p.b && OPEN.includes(p.p[0])) ? x : null; }); }
function halo(g, s, X, Y, c) { g.strokeStyle = c; g.lineWidth = 5; g.globalAlpha = .7; g.beginPath(); let o = 0; s.v.forEach((v, i) => { if (v == null) { o = 0; return; } const x = X(s.t0 + i * s.dt), y = Y(v); o ? g.lineTo(x, y) : g.moveTo(x, y); o = 1; }); g.stroke(); g.globalAlpha = 1; }
function marks(g, W, h, st, X) {
  g.textAlign = 'center'; g.textBaseline = 'middle';
  for (const p of st.u.phones) {
    const x = X(p.a), w = X(p.b) - x; if (x > W || x + w < 0) continue; const on = st.t >= p.a && st.t < p.b; g.fillStyle = on ? INK.sound : INK.grid; g.globalAlpha = on ? .28 : .55; g.fillRect(x + 1, 1, Math.max(1, w - 2), 22); g.globalAlpha = 1;
    if (p.p.endsWith('+')) { if (w > 34) { g.fillStyle = INK.soft; g.font = '11.5px "Source Sans 3", system-ui, sans-serif'; g.fillText('burst', x + w / 2, 12); } continue; }
    if (w > 7) { g.fillStyle = INK.ink; g.font = `${on ? 600 : 400} 16px "Charis SIL","Gentium Plus","Noto Sans",system-ui,sans-serif`; g.fillText(p.p, Math.max(6, Math.min(W - 6, x + w / 2)), 12); }
  }
  g.font = '11px "Source Sans 3", system-ui, sans-serif'; const NAME = { release: 'release', closure: 'closure', 'nasal closure': 'nasal closure', 'nasal release': 'nasal release', constriction: 'noise starts', 'voicing onset': 'voice starts', 'voicing offset': 'voice ends' }, used = [];
  for (const n in NAME) for (const e of st.u.events) {                  // where names would overlap, the more important mark keeps its name
    if (e.event !== n || e.t < st.view[0] || e.t > st.view[1]) continue; const x = X(e.t), w = g.measureText(NAME[n]).width / 2, c = Math.max(w, Math.min(W - w, x)); g.strokeStyle = INK.sound; g.lineWidth = 2; g.beginPath(); g.moveTo(x, 25); g.lineTo(x, 32); g.stroke();
    if (used.every(q => Math.abs(q[0] - c) > q[1] + w + 5)) { g.fillStyle = INK.soft; g.fillText(NAME[n], c, 39); used.push([c, w]); }
  }
}
