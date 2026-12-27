/* The film frame with the traced outline, a held outline for comparison, names of the parts, and the pull of four tongue muscles. */
const CROP = [34, 0, 400, 344];
const PART = [['Tongue', '#7fe3a8', 2.6], ['Lips and chin', '#ff9ec4', 2.2], ['Soft palate', '#ffd45e', 2.2], ['Hard palate', '#cfd6dd', 1.8], ['Back wall of the throat', '#8fc7ff', 1.8], ['Epiglottis', '#e2b6ff', 1.8], ['Larynx', '#ff8d7a', 2], ['Vocal folds (from an average)', '#ffffff', 2], ['Jaw (one shape, moved with the jaw)', '#4fd8e0', 1.8]];
/* Attachments in centimeters from the origin of the upper jaw, x to the lips and y up: articulatory_control/vt/muscles.py */
const CHIN = [2.5, -1.8], HYO = [-1.6, -3.9], STY = [-4.8, 5.0], INS = { GGp: [-2.2, -1.0], GGa: [1.2, 2.1], SG: [-.5, 1.5], HG: [-.8, .5] }, MNAME = { GGp: 'Genioglossus, rear', GGa: 'Genioglossus, front', SG: 'Styloglossus', HG: 'Hyoglossus' };

function drawFilm(cv, o) {
  const css = cv.clientWidth; if (!css) return; const dpr = Math.min(devicePixelRatio || 1, 2.5), W = Math.round(css * dpr), H = Math.round(W * CROP[3] / CROP[2]);
  if (cv.width !== W || cv.height !== H) { cv.width = W; cv.height = H; }
  const g = cv.getContext('2d'), z = W / CROP[2]; g.setTransform(1, 0, 0, 1, 0, 0); g.fillStyle = '#15181b'; g.fillRect(0, 0, W, H); g.setTransform(z, 0, 0, z, -CROP[0] * z, -CROP[1] * z); g.lineJoin = g.lineCap = 'round';
  if (o.img && o.film) { g.imageSmoothingQuality = 'high'; g.globalAlpha = o.outline ? .86 : 1; g.drawImage(o.img, 0, 0, 480, 360); g.globalAlpha = 1; }
  if (o.ghost) { g.setLineDash([]); for (const l of o.ghost.L) if (l[0] < 3 || l[0] === 8) path(g, l, '#ffffff', 1.5, .8); }
  if (o.rec && o.outline) {
    for (const l of [...o.rec.L].sort((a, b) => (b[0] === 8) - (a[0] === 8))) { const [, c, w] = PART[l[0]]; g.setLineDash(l[1] ? [] : [3, 4]); path(g, l, '#000000', w + 1.6, .45); path(g, l, c, w, 1); } g.setLineDash([]);
  }
  if (o.rec && o.pull) pulls(g, o.rec, o.pull);
  if (o.rec && o.names && o.outline) names(g, o.rec, z);
}
function path(g, l, c, w, a) { g.beginPath(); for (let i = 2; i < l.length; i += 2) { const x = l[i] / 10 + .5, y = l[i + 1] / 10 + .5; i === 2 ? g.moveTo(x, y) : g.lineTo(x, y); } g.strokeStyle = c; g.lineWidth = w; g.globalAlpha = a; g.stroke(); g.globalAlpha = 1; }
function pts(rec, k) { const P = []; for (const l of rec.L) if (l[0] === k) for (let i = 2; i < l.length; i += 2) P.push([l[i] / 10, l[i + 1] / 10]); return P; }
function say(g, t, x, y, al, c) { g.font = '600 11px "Source Sans 3", system-ui, sans-serif'; g.textAlign = al; g.textBaseline = 'middle'; g.lineWidth = 3.2; g.strokeStyle = 'rgba(0,0,0,.78)'; g.strokeText(t, x, y); g.fillStyle = c; g.fillText(t, x, y); }
function names(g, rec) {
  const T = pts(rec, 0), L = pts(rec, 1), V = pts(rec, 2), E = pts(rec, 5), X = pts(rec, 6), mid = P => P.reduce((a, p) => [a[0] + p[0] / P.length, a[1] + p[1] / P.length], [0, 0]), c = k => PART[k][1];
  if (T.length) { const m = mid(T); say(g, 'Tongue', m[0] + 34, m[1] + 26, 'center', c(0)); }
  if (L.length) { const x = Math.max(...L.map(p => p[0])), y = L.reduce((a, p) => p[0] > a[0] ? p : a, [0, 0])[1]; say(g, 'Lips', Math.min(x + 6, 408), y, 'left', c(1)); }
  if (V.length) { const y = Math.min(...V.map(p => p[1])), m = mid(V); say(g, 'Soft palate', m[0] - 8, Math.max(y - 10, 8), 'center', c(2)); }
  say(g, 'Hard palate', 258, 10, 'center', c(3));
  const B = pts(rec, 4); if (B.length) { const p = B[Math.floor(B.length * .62)]; say(g, 'Back wall', p[0] - 7, p[1] - 12, 'right', c(4)); say(g, 'of the throat', p[0] - 7, p[1] + 1, 'right', c(4)); }
  if (E.length) { const m = E.reduce((a, p) => p[1] < a[1] ? p : a, [0, 999]); say(g, 'Epiglottis', m[0] + 26, m[1] + 14, 'left', c(5)); }
  const J = pts(rec, 8); if (J.length) { const p = J[Math.min(10, J.length - 1)]; say(g, 'Jaw', p[0] - 4, p[1] + 13, 'center', c(8)); }
  if (X.length) { const m = mid(X); say(g, 'Larynx', m[0] + 30, m[1] + 4, 'left', c(6)); }
}
function pulls(g, rec, p) {
  const [th, ox, oy] = rec.h, C = Math.cos(th), S = Math.sin(th), px = q => { const x = 28 * q[0], y = -28 * q[1]; return [C * x - S * y + ox + .5, S * x + C * y + oy + .5]; };
  const ja = p.jaw - .7, c = [-.10 + p.x - .15 * ja, p.y - .5 * ja], chin = [CHIN[0] - .15 * ja, CHIN[1] - ja], from = { GGp: chin, GGa: chin, SG: STY, HG: HYO }; g.lineCap = 'butt';
  for (const k of ['SG', 'HG', 'GGa', 'GGp']) {
    const a = Math.max(0, p.act[k] || 0) / 100, A = px(from[k]), B = px([c[0] + INS[k][0], c[1] + INS[k][1]]);
    g.beginPath(); g.moveTo(...A); g.lineTo(...B); g.strokeStyle = 'rgba(0,0,0,.55)'; g.lineWidth = 2.6 + 15 * a; g.stroke(); g.strokeStyle = '#ff9a4d'; g.globalAlpha = .45 + .55 * Math.min(1, a * 3); g.lineWidth = 1.2 + 15 * a; g.stroke(); g.globalAlpha = 1;
    g.beginPath(); g.arc(...B, 2.6, 0, 7); g.fillStyle = '#ff9a4d'; g.fill();
    const f = { SG: .72, HG: .35, GGa: .55, GGp: .35 }[k], d = { SG: [-6, 0, 'right'], HG: [-7, 4, 'right'], GGa: [8, -4, 'left'], GGp: [4, 14, 'left'] }[k]; say(g, `${MNAME[k]} ${Math.round(100 * a)}%`, A[0] + f * (B[0] - A[0]) + d[0], Math.max(8, A[1] + f * (B[1] - A[1]) + d[1]), d[2], '#ffc79c');
  }
  g.lineCap = 'round';
}
