/* Formants from the amplitudes of the harmonics (discrete all-pole modeling,
 * El-Jaroudi and Makhoul, 1991), as in analysis/harmonic_formants.py. Ordinary
 * linear prediction pulls F1 toward the nearest harmonic and distorts responses. */
import { RootFinder } from '../dsp/formants.js?v=9f8351f';
const RATE = 16000, TOP = RATE / 2 * .95, W = 2 * Math.PI;

/* Samples a to b (at the new rate) of x, by windowed-sinc interpolation; the rest stays zero. */
export function toRate(x, fs, rate = RATE, from = 0, to = Infinity) {
  const n = Math.floor(x.length * rate / fs), y = new Float64Array(n), c = Math.min(1, rate / fs) * .95, H = Math.ceil(16 / c), K = new Map();
  const kernel = u => { const key = Math.round(u * 1e6); let k = K.get(key); if (!k) { k = new Float64Array(2 * H + 1); for (let j = -H; j <= H; j++) { const d = u - j, v = Math.PI * c * d; k[j + H] = c * (Math.abs(v) < 1e-9 ? 1 : Math.sin(v) / v) * (.5 + .5 * Math.cos(Math.PI * d / (H + 1))); } K.set(key, k); } return k; };
  for (let i = Math.max(0, Math.floor(from)); i < Math.min(n, to); i++) { const t = i * fs / rate, m = Math.floor(t + 1e-9), k = kernel(Math.max(0, t - m)); let s = 0; for (let j = Math.max(-H, -m); j <= H && m + j < x.length; j++) s += x[m + j] * k[j + H]; y[i] = s; }
  return y;
}
/* Inverse of a symmetric positive matrix, n by n, in place. */
function invert(M, n) { for (let k = 0; k < n; k++) { const p = 1 / M[k * n + k]; M[k * n + k] = 1; for (let j = 0; j < n; j++) M[k * n + j] *= p; for (let i = 0; i < n; i++) if (i !== k) { const f = M[i * n + k]; M[i * n + k] = 0; for (let j = 0; j < n; j++) M[i * n + j] -= f * M[k * n + j]; } } }

export class HarmonicFormants {
  constructor(order) { this.p = order; this.rf = new RootFinder(order); }
  /* x: sound at 16 kHz after pre-emphasis; at: center, samples; f0: Hz. Returns resonances, Hz, in rising order. */
  frame(x, at, f0) {
    const p = this.p, n = Math.round(4 * RATE / f0), a0 = at - (n >> 1), H = Math.floor(TOP / f0); if (a0 < 0 || a0 + n > x.length || H <= p * .5) return [];
    const P = new Float64Array(H); let sum = 0;
    for (let h = 1; h <= H; h++) { const w = W * h * f0 / RATE, c = Math.cos(w), s = Math.sin(w); let re = 0, im = 0, cr = Math.cos(w * (n - 1) / 2), ci = Math.sin(w * (n - 1) / 2); for (let i = 0; i < n; i++) { const v = x[a0 + i] * (.5 - .5 * Math.cos(W * (i + 1) / (n + 1))); re += v * cr; im += v * ci; const t = cr * c + ci * s; ci = ci * c - cr * s; cr = t; } P[h - 1] = re * re + im * im; sum += P[h - 1]; }
    if (!(sum > 0)) return []; const m = p + 1, C = new Float64Array(H * m), D = new Float64Array(H * m), R = new Float64Array(m);
    for (let h = 0; h < H; h++) { const w = W * (h + 1) * f0 / RATE, q = P[h] / sum; for (let k = 0; k < m; k++) { C[h * m + k] = Math.cos(w * k); D[h * m + k] = -Math.sin(w * k); R[k] += q * C[h * m + k]; } }
    const T = new Float64Array(m * m); for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) T[i * m + j] = R[Math.abs(i - j)] + (i === j ? 1e-7 * R[0] : 0); invert(T, m);
    let a = new Float64Array(m); const g = Math.sqrt(Math.max(T[0], 1e-12)); for (let i = 0; i < m; i++) a[i] = T[i * m] / g;
    for (let it = 0; it < 40; it++) {
      const hh = new Float64Array(m); for (let h = 0; h < H; h++) { let re = 0, im = 0; for (let k = 0; k < m; k++) { re += C[h * m + k] * a[k]; im += D[h * m + k] * a[k]; } const e = Math.max(re * re + im * im, 1e-18); re /= e; im /= -e; for (let k = 0; k < m; k++) hh[k] += (re * C[h * m + k] - im * D[h * m + k]) / H; }
      const b = new Float64Array(m); for (let i = 0; i < m; i++) { let s = 0; for (let j = 0; j < m; j++) s += T[i * m + j] * hh[j]; b[i] = .5 * a[i] + .5 * s; } let d = 0; for (let i = 0; i < m; i++) d = Math.max(d, Math.abs(b[i] - a[i])); a = b; if (d < 1e-5 * Math.abs(a[0])) break;
    }
    const lead = a[0]; for (let i = 0; i < m; i++) a[i] /= lead; this.rf.cold(); if (!this.rf.iterate(a, 80)) return []; const f = [];
    for (let i = 0; i < p; i++) { const re = this.rf.re[i], im = this.rf.im[i], v = Math.atan2(im, re) * RATE / W, bw = Math.abs(Math.log(Math.max(Math.hypot(re, im), 1e-9)) * RATE / Math.PI); if (v > 90 && bw < 400) f.push(v); }
    return f.sort((p, q) => p - q).slice(0, 4);
  }
}
export function preemph(x) { const y = new Float64Array(x.length); y[0] = x[0] ?? 0; for (let i = 1; i < x.length; i++) y[i] = x[i] - .97 * x[i - 1]; return y; }
