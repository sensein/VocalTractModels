/* Measurements on synthetic voices with known answers.
   node test/bench.js SECTION OUTDIR   SECTION: track | shift | glide | pitch | noise | timing
   Voices here differ from those used to choose the lifter length: other
   fundamental frequencies, formants moved by up to 6%, other source settings. */
import { VOWELS, synth, env, runEngine, median, quant, rng } from './synth.js';
import { Engine, NO_SHIFT } from '../dsp/engine.js';
import fs from 'node:fs';
const [, , what, dir = '/tmp/bench'] = process.argv, FS = 48000; fs.mkdirSync(dir, { recursive: true });
const F0 = { low: [105, 140, 175], high: [200, 240, 280, 320] }, order = { low: 17, high: 15 };
const save = (n, x) => fs.writeFileSync(`${dir}/${n}.f32`, Buffer.from(x.buffer, x.byteOffset, x.byteLength));
const out = []; const put = o => out.push(o); const R = rng(99);
function* voices(opts = {}) {
  for (const v of ['low', 'high']) for (const f0 of F0[v]) for (const [k, F] of Object.entries(VOWELS[v])) {
    if (opts.vowels && !opts.vowels.includes(k)) continue;
    const s = 0.94 + 0.12 * R(), F_ = F.map(q => q * s), seed = 11 + out.length;
    const make = G => synth(FS, opts.dur ?? .6, t => ({ f0: f0 * (1 + .02 * Math.sin(9 * t + 1)), f1: G[0], f2: G[1], f3: G[2], amp: env(t, .05, (opts.dur ?? .6) - .05) }), { voice: v, snr: opts.snr ?? 30, seed, jitter: .006, shimmer: .05, asp: .02 });
    yield { v, f0, k, F: F_, make, x: make(F_) };
  }
}
const base = (v, F, more = {}) => ({ gainDb: 0, ceilingDb: 0, gainRampMs: 1, order: order[v], prior: [F[0], F[1]], f0Floor: v === 'low' ? 70 : 140, f0Ceil: v === 'low' ? 260 : 450, ...more });
const mid = (fr, i) => fr.slice(75, 190).filter(q => q[5]).map(q => q[i]);
if (what === 'track' || what === 'noise') for (const snr of what === 'track' ? [30] : [20, 10]) for (const s of voices({ snr })) {
  if (what === 'track') save(`tr_${out.length}`, s.x);
  const { fr } = runEngine(new Engine(FS, base(s.v, s.F)), s.x), a = mid(fr, 5), b = mid(fr, 6), p = mid(fr, 4), vo = fr.slice(75, 190);
  const sd = q => (quant(q, .84) - quant(q, .16)) / 2;
  put({ v: s.v, f0: s.f0, k: s.k, F: s.F, snr, e1: median(a) / s.F[0] - 1, e2: median(b) / s.F[1] - 1, s1: sd(a) / s.F[0], s2: sd(b) / s.F[1], ef0: median(fr.slice(75, 190).filter(q => q[4]).map(q => 1200 * Math.log2(q[4] / (s.f0 * (1 + .02 * Math.sin(9 * (q[0] / FS - .012) + 1)))))), oct: p.filter(q => !q || Math.abs(Math.log2(q / s.f0)) > .2).length / p.length, voiced: vo.filter(q => q[3]).length / vo.length });
}
if (what === 'shift') for (const s of voices()) for (const [f1, f2] of [[.25, 0], [-.2, 0], [0, .12], [0, -.12], [.2, -.1]]) {
  const e = new Engine(FS, base(s.v, s.F)); e.setTrial({ ...NO_SHIFT, f1, f2 }); const { y, fr } = runEngine(e, s.x), n = `sh_${out.length}`; save(n, y); save(n + 'p', s.x);
  // the ideal answer: the same talker with the shifted formants
  save(n + 'i', s.make([s.F[0] * (1 + f1), s.F[1] * (1 + f2), s.F[2]]));
  let lo = 0, hi = 0, dr = 0; for (const q of fr.slice(75, 190)) if (q[3]) { hi++; if (q[15] < q[1] - 20) dr++; }
  put({ n, v: s.v, f0: s.f0, k: s.k, F: s.F, f1, f2, drop: dr / hi, dlev: median(fr.slice(75, 190).map(q => q[15] - q[1])) });
}
if (what === 'glide') for (const v of ['low', 'high']) for (const look of [0, 4, 8, 12]) for (const durMs of [100, 200]) {
  const g = v === 'low' ? [[760, 1300], [380, 2100]] : [[900, 1550], [480, 2600]], f = (t, i) => { const u = Math.max(0, Math.min(1, (t - .25) / (durMs / 1000))); return g[0][i] + (g[1][i] - g[0][i]) * (.5 - .5 * Math.cos(Math.PI * u)); };
  const lags = [[], []]; for (const f0 of F0[v]) {
    const x = synth(FS, .7, t => ({ f0, f1: f(t, 0), f2: f(t, 1), f3: 2900, amp: env(t, .05, .65) }), { voice: v, snr: 35, seed: f0 });
    const { fr } = runEngine(new Engine(FS, base(v, g[0], { lookaheadMs: look })), x);
    // the filter at output time t acts on the sound of time t - look
    for (const i of [0, 1]) { let best = 1e9, at = 0; for (let L = -5; L <= 40; L += .5) { let q = 0, m = 0; for (const r of fr) { const t = r[0] / FS + 128 / FS; if (r[5] && t > .2 && t < .55) { q += (r[5 + i] - f(t - L / 1000, i)) ** 2; m++; } } if (q / m < best) { best = q / m; at = L; } } lags[i].push(at - look); }
  }
  put({ v, look, durMs, lagF1: median(lags[0]), lagF2: median(lags[1]) });
}
if (what === 'pitch') for (const s of voices({ vowels: ['E', 'a', 'i'], dur: .9 })) for (const cents of [-200, -100, -50, 0, 50, 100, 200]) {
  const e = new Engine(FS, base(s.v, s.F, { pitchPath: true })); e.setTrial({ ...NO_SHIFT, cents, whole: false, onsetMs: 300 }); const { y, fr } = runEngine(e, s.x), n = `pi_${out.length}`; save(n, y); save(n + 'p', s.x);
  const D = e.psh.base; let ex = 0; if (!cents) for (let i = D; i < y.length - 128; i++) ex = Math.max(ex, Math.abs(y[i] - s.x[i - D]));
  put({ n, v: s.v, f0: s.f0, k: s.k, cents, on: e.shiftOnset / FS, delayMs: e.delayMs, identity: cents ? undefined : ex });
}
if (what === 'timing') {
  const s = [...voices({ vowels: ['E'], dur: 4 })], res = {};
  for (const [name, m] of [['formants', {}], ['formants and pitch', { pitchPath: true }]]) { const ts = []; for (const q of s) { const e = new Engine(FS, base(q.v, q.F, m)); e.setTrial({ ...NO_SHIFT, f1: .2, cents: m.pitchPath ? 100 : 0 }); const o = new Float32Array(128); for (let k = 0; k + 128 <= q.x.length; k += 128) { const t = performance.now(); e.process(q.x.subarray(k, k + 128), o); if (k > 48000) ts.push(performance.now() - t); } }
    res[name] = { quantum_ms: 128 / FS * 1000, median_ms: median(ts), p99_ms: quant(ts, .99), p999_ms: quant(ts, .999), max_ms: Math.max(...ts), n: ts.length }; }
  put(res);
}
fs.writeFileSync(`${dir}/${what}.json`, JSON.stringify(out));
