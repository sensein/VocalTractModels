/* Synthetic speech with known fundamental frequency and formants. */
export const VOWELS = {            // near the averages for American English men and women
  low: { i: [342, 2322, 3000], I: [427, 2034, 2684], E: [580, 1799, 2605], ae: [588, 1952, 2601], a: [768, 1333, 2522], O: [652, 997, 2538], U: [469, 1122, 2434], u: [378, 997, 2343], V: [623, 1200, 2550], r: [474, 1379, 1710] },
  high: { i: [437, 2761, 3372], I: [483, 2365, 3053], E: [731, 2058, 2979], ae: [669, 2349, 2972], a: [936, 1551, 2815], O: [781, 1136, 2824], U: [519, 1225, 2827], u: [459, 1105, 2735], V: [753, 1426, 2933], r: [523, 1588, 1929] },
};
export function rng(seed) { let s = seed >>> 0 || 1; return () => { s ^= s << 13; s >>>= 0; s ^= s >>> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; }; }
/* A talker that yields one sample per call to step({f0, f1, f2, f3, amp}). */
export class Talker {
  constructor(fs, { voice = 'low', seed = 1, jitter = 0.004, shimmer = 0.03, asp = 0.01 } = {}) {
    Object.assign(this, { fs, voice, jitter, shimmer, asp }); this.r = rng(seed); this.ph = 0; this.T = 1; this.A = 1; this.prev = 0; this.k = 0;
    this.hi = voice === 'low' ? [3500, 4500, 5500, 6500, 7500] : [4200, 5300, 6400, 7500];
    this.s = Array.from({ length: 3 + this.hi.length }, () => [0, 0, 0, 0, 0]); this.bw = [60, 90, 130, 200, 250, 300, 350, 400];
  }
  gauss() { return Math.sqrt(-2 * Math.log(this.r() + 1e-12)) * Math.cos(6.283185307 * this.r()); }
  step({ f0, f1, f2, f3, amp = 1 }) {
    const { fs } = this; this.ph += f0 * this.T / fs;
    if (this.ph >= 1) { this.ph -= 1; this.T = 1 + this.jitter * this.gauss(); this.A = 1 + this.shimmer * this.gauss(); }
    const oq = 0.6, t = this.ph / oq, g = t < 1 ? this.A * 6.75 * t * t * (1 - t) : 0;     // glottal flow
    let v = (g - this.prev) * fs / (f0 * 40) + this.asp * this.gauss() * (t < 1 ? 1 : 0.3); this.prev = g; v *= amp;
    if (this.k++ % 32 === 0) [f1, f2, f3, ...this.hi].forEach((f, i) => { const r = Math.exp(-Math.PI * this.bw[i] / fs), q = this.s[i]; q[2] = 2 * r * Math.cos(2 * Math.PI * f / fs); q[3] = -r * r; q[4] = 1 - q[2] - q[3]; });
    for (const q of this.s) { const y = q[4] * v + q[2] * q[0] + q[3] * q[1]; q[1] = q[0]; q[0] = y; v = y; }
    return v * 0.05;
  }
}
/* Whole utterance; par(t) gives the parameters at time t (s). */
export function synth(fs, dur, par, opt = {}) {
  const T = new Talker(fs, opt), n = Math.round(dur * fs), y = new Float32Array(n);
  for (let i = 0; i < n; i++) y[i] = T.step(par(i / fs));
  let e = 0; for (const v of y) e += v * v; const g = 0.05 / Math.sqrt(e / n), r = rng((opt.seed ?? 1) + 77), ns = opt.snr === undefined ? 0 : 0.05 * Math.pow(10, -opt.snr / 20);
  for (let i = 0; i < n; i++) y[i] = y[i] * g + (ns ? ns * Math.sqrt(-2 * Math.log(r() + 1e-12)) * Math.cos(6.283185307 * r()) : 0);
  return y;
}
export const env = (t, a, b, r = 0.03) => Math.max(0, Math.min(1, (t - a) / r, (b - t) / r));
export function runEngine(e, x, on) {
  const y = new Float32Array(x.length), fr = [];
  for (let k = 0; k + 128 <= x.length; k += 128) { const out = y.subarray(k, k + 128); fr.push(Float64Array.from(e.process(x.subarray(k, k + 128), out))); if (on) on(e, k); }
  return { y, fr };
}
export const median = a => { const b = [...a].sort((p, q) => p - q), n = b.length; return n ? (n % 2 ? b[(n - 1) / 2] : (b[n / 2 - 1] + b[n / 2]) / 2) : NaN; };
export const quant = (a, q) => { const b = [...a].sort((p, r) => p - r); return b[Math.min(b.length - 1, Math.floor(q * b.length))]; };
