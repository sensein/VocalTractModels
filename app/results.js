/* Quality and results of a session in the page, in the measures of
 * analysis/analyze.py. test/results.test.js compares the two. */
import { NF } from '../dsp/engine.js?v=993bd76';
import { HarmonicFormants, toRate, preemph } from './harmonic.js?v=993bd76';
const MEL = 1127.01048, DT = .005, PRE = .3, POST = .9, rest = () => new Promise(r => setTimeout(r));
const fin = a => a.filter(Number.isFinite), mean = a => { const b = fin(a); return b.length ? b.reduce((s, v) => s + v, 0) / b.length : NaN; };
export const median = a => { const b = fin(a).sort((p, q) => p - q), n = b.length; return n ? (n % 2 ? b[(n - 1) / 2] : (b[n / 2 - 1] + b[n / 2]) / 2) : NaN; };
const variance = a => { const b = fin(a), m = mean(b); return b.length > 1 ? b.reduce((s, v) => s + (v - m) ** 2, 0) / (b.length - 1) : NaN; };
/* Linear interpolation; NaN outside the points. */
function interp(g, x, y) { const out = new Float64Array(g.length).fill(NaN); let j = 0; for (let i = 0; i < g.length; i++) { if (!x.length || g[i] < x[0] || g[i] > x[x.length - 1]) continue; while (j < x.length - 2 && x[j + 1] < g[i]) j++; const w = x.length > 1 ? (g[i] - x[j]) / (x[j + 1] - x[j]) : 0; out[i] = x.length > 1 ? y[j] + w * (y[j + 1] - y[j]) : y[0]; } return out; }

/* Level of the voiced part of a trial, dB full scale. */
export function trialLevel(t) { const l = []; for (let k = 0; k < t.frames.length; k += NF) if (t.frames[k + 3]) l.push(t.frames[k + 1]); l.sort((a, b) => a - b); return l.length ? l[Math.min(l.length - 1, Math.floor(.95 * l.length))] : NaN; }

/* Reduction by the limiter in the voiced part that enters the analysis: from 200 ms before to
   900 ms after the shift, or the whole voiced part of a sustained trial. Median in dB, and the
   share of that part lowered by more than 3 dB. */
export function limiting(t) {
  const F = t.frames, S = t.def.shift, on = (t.shiftOnset ?? (t.voiceOnset ?? 0) + (S.onsetMs ?? 0) / 1000), a = S.whole || t.def.phase !== 'test' ? 0 : on - .2, b = S.whole || t.def.phase !== 'test' ? Infinity : on + .9, l = [];
  for (let k = 0; k < F.length; k += NF) { const s = F[k] / t.fs; if (F[k + 3] && s >= a && s <= b) l.push(F[k + 12]); } return l.length ? { median: median(l), share: l.filter(v => v < -3).length / l.length } : { median: 0, share: 0 };
}
/* Reasons to exclude a recording, and reasons to keep it but look at it. */
export const EXCLUDE = { silent: 'No voice was found', early: 'The voice ended before the shift or within 300 ms of it', brief: 'A short sound at the start was taken for the voice, so the vowel was not shifted', loud: 'The microphone was overloaded', muted: 'The sound was muted' };
export const CHECK = { short: 'The voice ended 300 to 900 ms after the shift, so the late response is missing', limited: 'The limiter lowered the analyzed part by more than 3 dB in the median, so the feedback was softer than set', started: 'The voice was already on when the recording started', soft: 'The voice was more than 10 dB softer than in the calibration', lost: 'Sound may have been lost' };
const bad = q => q.some(r => r in EXCLUDE);
export const usable = (t, meta) => !bad(quality(t, meta));
const voicedAfter = (t, at) => { let n = 0; for (let k = 0; k < t.frames.length; k += NF) if (t.frames[k + 3] && t.frames[k] / t.fs > at) n++; return n * 128 / t.fs; };
/* One attempt per trial: the one with the fewest problems, and the later one of equals. */
export function chosen(trials, meta) { const best = new Map(), rank = t => { const q = quality(t, meta); return bad(q) ? 2 : q.includes('short') ? 1 : 0; }; for (const t of trials) { const b = best.get(t.def.index); if (!b || rank(t) <= rank(b)) best.set(t.def.index, t); } return [...best.values()]; }
export function quality(t, meta = {}) {
  const r = [], S = t.def.shift, cal = meta.calibration?.ok ? meta.calibration.speechDb : null;
  if (t.muted) r.push('muted'); else if (t.voiceOnset === null) r.push('silent');
  else {
    if (!S.whole && t.def.phase === 'test') { const left = (t.voiceOffset ?? t.duration) - t.voiceOnset - S.onsetMs / 1000; if (left < .3) r.push((t.voiceOffset ?? t.duration) - t.voiceOnset < .25 && voicedAfter(t, t.voiceOffset) > .3 ? 'brief' : 'early'); else if (left < .9) r.push('short'); }
    if (t.voiceOnset < .02) r.push('started'); if (cal !== null && trialLevel(t) < cal - 10) r.push('soft'); if (limiting(t).median < -3) r.push('limited');
  }
  if (t.peak > .98) r.push('loud'); if (t.clockJump > 20 || t.gapMs > 3) r.push('lost'); return r;
}
export function summary(trials, meta, planned) {
  const count = {}, cond = {}, last = new Map(chosen(trials, meta).map(t => [t.def.index, t]));
  for (const t of last.values()) { const q = quality(t, meta), k = t.def.phase === 'test' ? t.def.condition : t.def.condition === 'probe' ? 'probe' : t.def.phase, c = cond[k] ??= { usable: 0, recorded: 0 }; c.recorded++; if (!bad(q)) c.usable++; for (const r of q) count[r] = (count[r] ?? 0) + 1; }
  const good = [...last.values()].filter(t => usable(t, meta)).length, notes = [];
  if (!meta.deviceDelay) notes.push('The delay of the device was not measured, so latencies include it.'); if (meta.leakage?.found) notes.push('The microphone picked up the headphones (leakage).');
  if (meta.device?.inputSettings && ['echoCancellation', 'noiseSuppression', 'autoGainControl', 'voiceIsolation'].some(k => meta.device.inputSettings[k])) notes.push('The browser changed the microphone signal (echo cancellation, noise suppression, or gain control).');
  const strict = [...last.values()].filter(t => t.limiterDb < -3).length, now = count.limited ?? 0; if (strict > now) notes.push(`The limiter lowered the output by more than 3 dB at some moment in ${strict} ${strict === 1 ? 'trial' : 'trials'}. An earlier version of this page excluded them. It lowers the level and hardly changes the shift, so they are kept.`);
  return { usable: good, recorded: last.size, planned: planned ?? last.size, count, cond, notes };
}

export function measured(design) { if (design.toward) return 'vector'; const c = design.kind === 'within' ? design.conditions : [design.shift]; return c.some(q => q.f1) ? 'f1' : c.some(q => q.f2) ? 'f2' : 'f0'; }
const shiftOf = (t, w) => w === 'f0' ? 2 ** (t.def.shift.cents / 1200) - 1 : t.def.shift[w];

/* F1, F2, or F0 of the produced sound every 5 ms, between a and b (s). */
export function track(t, which, a = 0, b = Infinity, step = 1) {
  const { frames: F, fs } = t, n = F.length / NF, g = [], both = which === 'both'; for (let i = 0; i * DT < t.duration; i++) g.push(i * DT); const y = new Float64Array(g.length).fill(NaN);
  const col = (j, late) => { const x = [], v = []; for (let k = 0; k < n; k++) if (F[k * NF + 3] && F[k * NF + j] > 0) { x.push((F[k * NF] + 128) / fs - late); v.push(F[k * NF + j]); } return x.length > 5 ? interp(g, x, v) : new Float64Array(g.length).fill(NaN); };
  const on = interp(g, Array.from({ length: n }, (_, k) => F[k * NF] / fs), Array.from({ length: n }, (_, k) => F[k * NF + 3])), voiced = i => on[i] >= .5;
  if (which === 'f0') { const f = col(4, .012); for (let i = 0; i < g.length; i++) if (voiced(i)) y[i] = f[i]; return { g, y }; }
  // The live track guides the choice of the resonance. Single errors of it are taken out by a running median.
  const f0 = col(4, .015), guide = j => { const r0 = col(j, .015), ref = r0.map((_, i) => median(Array.from(r0.subarray(Math.max(0, i - 5), i + 6)))), mid = median([...ref].filter((_, i) => voiced(i))); return { ref, near: v => Math.abs(v / mid - 1) <= .3, y: new Float64Array(g.length).fill(NaN) }; }, L = (both ? [5, 6] : [which === 'f1' ? 5 : 6]).map(guide), out = { g, y: L[0].y, y2: L[1]?.y }, m = median([...f0].filter((_, i) => voiced(i))); if (!(m > 0)) return out;
  if (!t.produced?.length) { for (const q of L) for (let i = 0; i < g.length; i++) if (voiced(i) && q.near(q.ref[i])) q.y[i] = q.ref[i]; return out; }        // a session without its sound
  const H = new HarmonicFormants(m < 170 ? 19 : 17), x = preemph(toRate(t.produced, fs, 16000, (a - .05) * 16000, (b + .05) * 16000));
  for (let i = 0; i < g.length; i += step) {
    if (g[i] < a || g[i] > b || !voiced(i) || !(f0[i] > 40)) continue; const f = H.frame(x, Math.round(g[i] * 16000), f0[i]); for (const { ref, near, y } of L) { let best = NaN; for (const v of f) if (!(Math.abs(v - ref[i]) >= Math.abs(best - ref[i]))) best = v; if (Math.abs(best / ref[i] - 1) <= .3 && near(best)) y[i] = best; } }
  return out;
}
/* Change point: zero, then a line up to 70% of the first peak. */
export function onset(y, tm, lo = .03, hi = .6) {
  const k = y.map((_, i) => { let s = 0; for (let j = -3; j <= 3; j++) s += Number.isFinite(y[i + j]) ? y[i + j] / 7 : 0; return s; }), w = tm.map((_, i) => i).filter(i => tm[i] >= lo - 1e-9 && tm[i] <= hi + 1e-9), pk = Math.max(...w.map(i => k[i])); if (!(pk > 0)) return NaN;
  const top = w.find(i => k[i] >= .95 * pk), end = tm[w.find(i => k[i] >= .7 * pk && i <= top)], x = [], z = []; tm.forEach((t, i) => { if (t >= -.15 - 1e-9 && t <= end + 1e-9 && Number.isFinite(y[i])) { x.push(t); z.push(y[i]); } });
  let best = Infinity, at = NaN; for (let t0 = 0; t0 < end - .01; t0 += .001) { let rz = 0, rr = 1e-12; x.forEach((t, i) => { const r = Math.max(0, t - t0); rz += r * z[i]; rr += r * r; }); const c = Math.max(0, rz / rr); let e = 0; x.forEach((t, i) => { e += (z[i] - c * Math.max(0, t - t0)) ** 2; }); if (e < best) { best = e; at = t0; } } return at;
}
export async function analyze(trials, meta, onprogress = () => {}) {
  const which = measured(meta.design), ok = chosen(trials, meta).filter(t => usable(t, meta)); return meta.design.kind === 'within' ? within(ok, meta, which, onprogress) : sustained(ok, which, onprogress);
}
async function within(trials, meta, which, onprogress) {
  const lag = (meta.deviceDelay?.medianMs ?? 0) / 1000, N = Math.round((PRE + POST) / DT), tm = Array.from({ length: N }, (_, i) => -PRE + i * DT), rows = [], vec = which === 'vector'; let done = 0;
  for (const t of trials) {
    onprogress(done++ / trials.length); await rest(); if (t.def.phase !== 'test' || t.shiftOnset === null) continue; const on = t.shiftOnset + lag, { g, y, y2 } = track(t, vec ? 'both' : which, on - PRE - .02, on + POST + .02, 2), base = v => median(v.filter((_, i) => g[i] >= on - .2 && g[i] < on)), b = base(y); if (!Number.isFinite(b)) continue;
    if (vec) { const c = base(y2); if (!Number.isFinite(c)) continue; const S = t.def.shift, D = Math.hypot(S.f1, S.f2), at = (v, r) => { const x = [], z = []; g.forEach((q, i) => { if (Number.isFinite(v[i])) { x.push(q - on); z.push(MEL * Math.log((700 + v[i]) / (700 + r))); } }); return interp(tm, x, z); }; rows.push({ s: Math.sign(S.f1) * D, u: D ? [S.f1 / D, S.f2 / D] : null, r: [at(y, b), at(y2, c)] }); continue; }
    const x = [], v = []; g.forEach((q, i) => { if (Number.isFinite(y[i])) { x.push(q - on); v.push(y[i] / b); } }); rows.push({ s: shiftOf(t, which), r: interp(tm, x, v) });
  }
  const C = rows.filter(r => !r.s), out = { kind: 'within', which, timeMs: tm.map(t => Math.round(t * 1000)), corrected: !!meta.deviceDelay, groups: {} }; if (C.length < 2) return { ...out, few: 'Fewer than two control trials with a voice reached the shift time.' };
  // Shifts of both formants: the change against the control trials, in mels, projected on the direction opposite to the shift.
  const dot = (a, i, u) => a[0][i] * u[0] + a[1][i] * u[1], vresp = (c, P) => tm.map((_, i) => { const m = [0, 1].map(k => mean(c.map(r => r.r[k][i]))); return mean(P.map(p => (m[0] * p.u[0] + m[1] * p.u[1] - dot(p.r, i, p.u)) / Math.abs(p.s))); });
  const vse = (C, P) => tm.map((_, i) => { const n = fin(P.map(p => p.r[0][i])).length, c = C.map(r => r.r[0][i]), one = P.map(p => p.u), U = [mean(one.map(u => u[0])), mean(one.map(u => u[1]))], D = mean(P.map(p => Math.abs(p.s))); return Math.sqrt(variance(C.map(r => dot(r.r, i, U))) / fin(c).length / D ** 2 + variance(P.map(p => dot(p.r, i, p.u) / Math.abs(p.s))) / n); });
  const at = (R, i) => R.map(r => r.r[i]), resp = (c, P) => vec ? vresp(c, P) : tm.map((_, i) => { const m = mean(at(c, i)); return mean(P.map(p => (m - p.r[i]) / m / p.s)); }), over = (m, a, b) => mean(m.filter((_, i) => tm[i] >= a - 1e-9 && tm[i] < b - 1e-9)) * 100, num = m => ({ comp300: over(m, .275, .33), compEnd: over(m, .75, .9), latencyMs: onset(m, tm) * 1000 });
  let seed = 1; const pick = R => R.map(() => { seed = (seed * 48271) % 2147483647; return R[seed % R.length]; });
  for (const [name, f] of [['all', r => r.s], ['up', r => r.s > 0], ['down', r => r.s < 0]]) {
    const P = rows.filter(f); if (P.length < 2) continue; await rest(); const m = resp(C, P), se = vec ? vse(C, P) : tm.map((_, i) => { const c = at(C, i), k = mean(c); return Math.sqrt(variance(c) / fin(c).length / k ** 2 / mean(P.map(p => p.s)) ** 2 * (name === 'all' ? mean(P.map(p => Math.sign(p.s))) ** 2 : 1) + variance(P.map(p => (k - p.r[i]) / k / p.s)) / fin(at(P, i)).length); });
    const B = []; for (let b = 0; b < 200; b++) { const q = resp(pick(C), pick(P)); B.push([over(q, .275, .33), over(q, .75, .9)]); } const ci = j => { const v = fin(B.map(q => q[j])).sort((a, b) => a - b); return v.length ? [v[Math.floor(.025 * v.length)], v[Math.floor(.975 * v.length)]] : [NaN, NaN]; };
    out.groups[name] = { ...num(m), ci300: ci(0), ciEnd: ci(1), n: P.length, nControl: C.length, shift: median(P.map(p => Math.abs(p.s))), curve: m.map(v => v * 100), low: m.map((v, i) => (v - 1.96 * se[i]) * 100), high: m.map((v, i) => (v + 1.96 * se[i]) * 100) };
  }
  return out;
}
async function sustained(trials, which, onprogress) {
  const T = []; let done = 0; for (const t of trials) { onprogress(done++ / trials.length); await rest(); const a = t.voiceOnset, b = t.voiceOffset ?? t.duration, m = a + .4 * (b - a), e = a + .6 * (b - a), { g, y } = track(t, which, a + .03, Math.max(e, a + .12)); T.push({ index: t.def.index, phase: t.def.phase, probe: t.def.condition === 'probe', s: shiftOf(t, which), early: mean(y.filter((_, i) => g[i] >= a + .05 && g[i] < a + .11)), middle: mean(y.filter((_, i) => g[i] >= m && g[i] <= e)) }); }
  const base = T.filter(t => t.phase === 'baseline' && !t.probe), out = { kind: 'sustained', which }; if (!base.length) return { ...out, few: 'No baseline trial with a voice.' };
  const b0 = mean(base.map(t => t.early)), b1 = mean(base.map(t => t.middle)), full = T.reduce((m, t) => Math.abs(t.s) > Math.abs(m) ? t.s : m, 0); if (!full) return { ...out, few: 'No shifted trial with a voice.' };
  for (const t of T) { t.early = (b0 - t.early) / b0 / full * 100; t.middle = (b1 - t.middle) / b1 / full * 100; } const of = p => T.filter(t => t.phase === p && !t.probe), m = a => mean(a.map(t => t.early));
  return { ...out, trials: T, shift: full, adaptation: m(of('hold').slice(-10)), aftereffect: m(of('washout').slice(0, 5)), baselineSd: Math.sqrt(variance(base.map(t => (b0 - t.early) && t.early))) };
}

// ---------------------------------------------------------------- charts
const NAME = { f1: 'F1', f2: 'F2', f0: 'Pitch', vector: 'F1 and F2' }, esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
const nice = v => { const p = 10 ** Math.floor(Math.log10(v)), q = v / p; return (q <= 1 ? 1 : q <= 2 ? 2 : q <= 5 ? 5 : 10) * p; };
/* Returns SVG text. Position and value of the pointer are added by the page (data-*). */
export function chart(R, W = 720, H = 320, names = { up: 'Up', down: 'Down' }) {
  const L = 52, Rm = 64, T = 28, B = 46, w = W - L - Rm, h = H - T - B, series = []; let x0, x1, ys = [], ticks, label, marks = '';
  if (R.kind === 'within') { x0 = -300; x1 = 900; ticks = [-300, 0, 300, 600, 900]; label = 'Time after the shift reached the ear, ms'; for (const k of ['up', 'down']) if (R.groups[k]) { const G = R.groups[k]; series.push({ k, G }); ys.push(...G.curve, ...G.low.filter((_, i) => i % 4 === 0), ...G.high.filter((_, i) => i % 4 === 0)); } }
  else { const n = Math.max(...R.trials.map(t => t.index)); x0 = 0; x1 = n + 1; const s = nice(n / 5); ticks = []; for (let v = s; v <= n; v += s) ticks.push(v); label = 'Trial'; ys = R.trials.filter(t => !t.probe).map(t => t.early); }
  ys = fin(ys).sort((a, b) => a - b); const cut = q => ys[Math.min(ys.length - 1, Math.floor(q * ys.length))] ?? 0; let lo = Math.min(-10, cut(.01)), hi = Math.max(10, cut(.99)); const st = nice((hi - lo) / 5); lo = Math.floor(lo / st) * st; hi = Math.ceil(hi / st) * st;
  const X = v => L + (v - x0) / (x1 - x0) * w, Y = v => T + (hi - Math.max(lo, Math.min(hi, v))) / (hi - lo) * h, f = v => v.toFixed(1); let g = '';
  for (let v = lo; v <= hi + 1e-9; v += st) g += `<line class="${Math.abs(v) < 1e-9 ? 'zero' : 'grid'}" x1="${L}" x2="${L + w}" y1="${f(Y(v))}" y2="${f(Y(v))}"/><text x="${L - 8}" y="${f(Y(v) + 4)}" text-anchor="end">${Math.round(v * 10) / 10}</text>`;
  for (const v of ticks) g += `<text x="${f(X(v))}" y="${T + h + 20}" text-anchor="middle">${v}</text>`;
  if (R.kind === 'within') {
    g += `<line class="zero" x1="${f(X(0))}" x2="${f(X(0))}" y1="${T}" y2="${T + h}"/>`; const path = a => { let s = '', on = false; a.forEach((v, i) => { if (!Number.isFinite(v)) { on = false; return; } s += `${on ? 'L' : 'M'}${f(X(R.timeMs[i]))} ${f(Y(v))}`; on = true; }); return s; }, ends = [];
    for (const { k, G } of series) { const i = G.curve.map((_, i) => i).filter(i => Number.isFinite(G.low[i]) && Number.isFinite(G.high[i])); if (i.length) marks += `<path class="band ${k}" d="M${i.map(j => `${f(X(R.timeMs[j]))} ${f(Y(G.high[j]))}`).join('L')}L${i.reverse().map(j => `${f(X(R.timeMs[j]))} ${f(Y(G.low[j]))}`).join('L')}Z"/>`; marks += `<path class="curve ${k}" d="${path(G.curve)}"/>`; ends.push([k, Y(fin(G.curve).at(-1) ?? 0)]); }
    if (ends.length === 2 && Math.abs(ends[0][1] - ends[1][1]) < 18) { const m = (ends[0][1] + ends[1][1]) / 2, up = ends[0][1] <= ends[1][1] ? 0 : 1; ends[up][1] = m - 9; ends[1 - up][1] = m + 9; } for (const [k, y] of ends) marks += `<text class="name" x="${L + w + 8}" y="${f(y + 4)}">${esc(names[k])}</text>`;
  } else {
    let from = 0; for (const p of ['baseline', 'ramp', 'hold', 'washout']) { const q = R.trials.filter(t => t.phase === p); if (!q.length) continue; const a = Math.max(from + .5, q[0].index - .5), b = q.at(-1).index + .5; if (from) g += `<line class="grid" x1="${f(X(a))}" x2="${f(X(a))}" y1="${T - 12}" y2="${T + h}"/>`; g += `<text x="${f(X(a) + 4)}" y="${T - 8}">${p[0].toUpperCase() + p.slice(1)}</text>`; from = q.at(-1).index; }
    for (const t of R.trials) if (!t.probe && Number.isFinite(t.early)) marks += `<circle class="dot" cx="${f(X(t.index))}" cy="${f(Y(t.early))}" r="4"/>`;
  }
  const title = R.kind === 'within' ? `${NAME[R.which]} response opposed to the shift` : `${NAME[R.which]} change opposed to the shift, early vowel`;
  return { svg: `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(title)}, percent of the shift">${g}${marks}<text x="${L + w / 2}" y="${H - 6}" text-anchor="middle">${label}</text><line id="cross" class="zero" y1="${T}" y2="${T + h}" x1="0" x2="0" visibility="hidden"/><rect id="hit" x="${L}" y="${T}" width="${w}" height="${h}" fill="none" pointer-events="all"/></svg>`, title: `${title}, % of the shift`, at: px => x0 + (px - L) / w * (x1 - x0), x: X };
}
