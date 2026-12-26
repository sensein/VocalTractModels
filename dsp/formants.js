/* Online formant tracking by linear prediction.
 *
 * The method follows Audapter (audapter_mex, lpc_formant.cpp; Copyright 2015
 * Authors of Audapter, Apache License 2.0): pre-emphasis, Hann window,
 * optional cepstral liftering, autocorrelation linear prediction, selection of
 * roots by dynamic programming on bandwidth, distance to a prior, and
 * continuity (Xia and Espy-Wilson, 2000), then an average weighted by the
 * short-time level. Cost weights and averaging length are Audapter's defaults.
 *
 * Written anew for this file: the root finder (Aberth iteration; Audapter uses
 * the hqr routine from Numerical Recipes, whose license does not allow
 * redistribution), liftering applied to the power spectrum, and the assignment
 * of roots to tracks. No allocation happens after construction.
 */

const TWO_PI = 2 * Math.PI;

/* In-place complex radix-2 FFT with precomputed twiddles. */
export class FFT {
  constructor(n) {
    this.n = n;
    this.cos = new Float64Array(n / 2); this.sin = new Float64Array(n / 2);
    for (let i = 0; i < n / 2; i++) { this.cos[i] = Math.cos(TWO_PI * i / n); this.sin[i] = Math.sin(TWO_PI * i / n); }
    this.rev = new Uint32Array(n);
    const bits = Math.log2(n);
    for (let i = 0; i < n; i++) { let r = 0; for (let b = 0; b < bits; b++) if (i & (1 << b)) r |= 1 << (bits - 1 - b); this.rev[i] = r; }
  }
  run(re, im) {
    const { n, rev, cos, sin } = this;
    for (let i = 0; i < n; i++) { const j = rev[i]; if (j > i) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; } }
    for (let size = 2; size <= n; size *= 2) {
      const half = size / 2, step = n / size;
      for (let s = 0; s < n; s += size) for (let k = 0, w = 0; k < half; k++, w += step) {
        const a = s + k, b = a + half, c = cos[w], d = -sin[w];
        const xr = re[b] * c - im[b] * d, xi = re[b] * d + im[b] * c;
        re[b] = re[a] - xr; im[b] = im[a] - xi; re[a] += xr; im[a] += xi;
      }
    }
  }
}

/* Roots of a real monic polynomial z^p + a[1] z^(p-1) + ... + a[p]. */
export class RootFinder {
  constructor(p) { this.p = p; this.re = new Float64Array(p); this.im = new Float64Array(p); this.cold(); }
  cold() {
    // Unequal angles, so that no start point is the conjugate of another.
    for (let i = 0; i < this.p; i++) { const t = TWO_PI * (i + 0.35) / this.p; this.re[i] = 0.92 * Math.cos(t); this.im[i] = 0.92 * Math.sin(t); }
  }
  iterate(a, maxIter) {
    const { p, re, im } = this;
    for (let it = 0; it < maxIter; it++) {
      let worst = 0;
      for (let i = 0; i < p; i++) {
        const x = re[i], y = im[i];
        let br = 1, bi = 0, dr = 0, di = 0, t;               // Horner, value and derivative
        for (let k = 1; k <= p; k++) {
          t = dr * x - di * y + br; di = dr * y + di * x + bi; dr = t;
          t = br * x - bi * y + a[k]; bi = br * y + bi * x; br = t;
        }
        let den = dr * dr + di * di; if (den < 1e-300) den = 1e-300;
        const nr = (br * dr + bi * di) / den, ni = (bi * dr - br * di) / den;   // Newton step
        let sr = 0, si = 0;
        for (let j = 0; j < p; j++) if (j !== i) {
          const ur = x - re[j], ui = y - im[j], m = ur * ur + ui * ui + 1e-30; sr += ur / m; si -= ui / m;
        }
        const qr = 1 - (nr * sr - ni * si), qi = -(nr * si + ni * sr), qm = qr * qr + qi * qi + 1e-300;
        const wr = (nr * qr + ni * qi) / qm, wi = (ni * qr - nr * qi) / qm;
        re[i] = x - wr; im[i] = y - wi;
        const step = wr * wr + wi * wi; if (step > worst) worst = step;
      }
      if (worst < 1e-16) return true;
      if (!(worst < 1e12)) return false;
    }
    return false;
  }
  solve(a) {                         // starts from the roots of the previous frame
    if (this.iterate(a, 12)) return true;
    this.cold();
    const ok = this.iterate(a, 60);
    if (!ok) this.cold();
    return ok;
  }
}

export const TRACK_MIN = [0, 350, 1200, 2000], TRACK_MAX = [1500, 3500, 4500, 5000];

export class FormantTracker {
  /* fs: analysis rate (Hz); order: prediction order; winMs: window length;
     liftMs: cepstral lifter length in ms, 0 for none, or a negative number for
     that fraction of the current pitch period (-0.65 is 0.65 of a period); prior: [F1, F2] in Hz. */
  constructor({ fs, order = 17, winMs = 18, liftMs = 0, prior = [591, 1314], avgMs = 16, hopMs = 128 / 48,
                aCost = 1, bCost = 0.8, gCost = 1, lastFF = 0.95 } = {}) {
    Object.assign(this, { fs, order, aCost, bCost, gCost });
    this.lastFF = Math.pow(lastFF, hopMs / 2);           // Audapter's 0.95 is per 2 ms frame
    this.n = Math.round(winMs * fs / 1000);
    this.win = new Float64Array(this.n);
    for (let i = 0; i < this.n; i++) this.win[i] = 0.5 - 0.5 * Math.cos(TWO_PI * (i + 1) / (this.n + 1));
    this.lift = Math.round(Math.max(0, liftMs) * fs / 1000); this.liftT = liftMs < 0 ? -liftMs : 0; if (this.liftT) this.lift = Math.round(0.0035 * fs);
    if (this.lift) {
      const nfft = 2 ** Math.ceil(Math.log2(this.n * 1.5));
      this.fft = new FFT(nfft); this.fr = new Float64Array(nfft); this.fi = new Float64Array(nfft);
    }
    this.x = new Float64Array(this.n); this.r = new Float64Array(order + 1);
    this.a = new Float64Array(order + 1); this.tmp = new Float64Array(order + 1);
    this.roots = new RootFinder(order);
    this.cf = new Float64Array(order); this.cb = new Float64Array(order);
    this.prior = new Float64Array([prior[0], prior[1], 2500, 3500]);
    this.last = new Float64Array([prior[0], prior[1], 2500, 3500]);
    this.nT = 4; this.pick = new Int32Array(4);
    this.cost = new Float64Array(4 * order); this.back = new Int32Array(4 * order);
    this.navg = Math.max(1, Math.round(avgMs / hopMs));
    this.hist = new Float64Array(this.navg * 5); this.hi = 0; this.hn = 0;
    this.f = new Float64Array(2); this.bw = new Float64Array(2); this.raw = new Float64Array(4);
    this.ok = false;
  }
  reset() { this.hi = 0; this.hn = 0; this.ok = false; this.last.set(this.prior); }
  /* buf: ring buffer of pre-emphasized samples; end: index after the newest
     sample; weight: level of the signal at the center of the window. */
  process(buf, mask, end, weight, f0 = 0) {
    if (this.liftT && f0 > 0) this.lift = Math.round(Math.max(0.0015, Math.min(0.006, this.liftT / f0)) * this.fs);
    const { n, win, x, r, a, tmp, order } = this;
    for (let i = 0; i < n; i++) x[i] = buf[(end - n + i) & mask] * win[i];
    if (this.lift) this.liftedAutocorr(); else for (let k = 0; k <= order; k++) { let s = 0; for (let i = k; i < n; i++) s += x[i] * x[i - k]; r[k] = s; }
    if (!(r[0] > 1e-14)) return this.ok = this.hn > 0;
    r[0] *= 1 + 1e-9;
    let e = r[0]; a.fill(0); a[0] = 1;
    for (let i = 1; i <= order; i++) {
      let k = r[i]; for (let j = 1; j < i; j++) k += a[j] * r[i - j];
      k /= -e; for (let j = 1; j < i; j++) tmp[j] = a[j] + k * a[i - j];
      for (let j = 1; j < i; j++) a[j] = tmp[j];
      a[i] = k; e *= 1 - k * k;
    }
    if (!this.roots.solve(a)) return this.ok = this.hn > 0;
    // Candidates: roots of positive angle, in order of frequency.
    const { re, im } = this.roots; let nc = 0;
    for (let i = 0; i < order; i++) if (im[i] > 1e-6) {
      const f = Math.atan2(im[i], re[i]) * this.fs / TWO_PI, b = -0.5 * Math.log(re[i] * re[i] + im[i] * im[i]) * this.fs / Math.PI;
      let k = nc++; while (k > 0 && this.cf[k - 1] > f) { this.cf[k] = this.cf[k - 1]; this.cb[k] = this.cb[k - 1]; k--; }
      this.cf[k] = f; this.cb[k] = b;
    }
    if (!this.assign(nc)) return this.ok = this.hn > 0;
    for (let t = 0; t < this.nT; t++) { const f = this.cf[this.pick[t]]; this.raw[t] = f; this.last[t] = (1 - this.lastFF) * f + this.lastFF * this.last[t]; }
    const h = this.hist, p = this.hi * 5, w = weight + 1e-9;
    h[p] = w; h[p + 1] = w * this.raw[0]; h[p + 2] = w * this.raw[1]; h[p + 3] = w * this.cb[this.pick[0]]; h[p + 4] = w * this.cb[this.pick[1]];
    this.hi = (this.hi + 1) % this.navg; if (this.hn < this.navg) this.hn++;
    let sw = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
    for (let i = 0; i < this.hn; i++) { const q = ((this.hi - 1 - i + this.navg * 2) % this.navg) * 5; sw += h[q]; s1 += h[q + 1]; s2 += h[q + 2]; s3 += h[q + 3]; s4 += h[q + 4]; }
    this.f[0] = s1 / sw; this.f[1] = s2 / sw; this.bw[0] = s3 / sw; this.bw[1] = s4 / sw;
    return this.ok = true;
  }
  /* Least total cost over strictly increasing choices of candidates. */
  assign(nc) {
    const { nT, cost, back, order } = this; if (nc < nT) return false;
    for (let t = 0; t < nT; t++) {
      let best = Infinity, arg = -1;
      for (let c = 0; c < nc; c++) {
        const f = this.cf[c]; let v = Infinity;
        const enter = t === 0 ? 0 : best;                       // best cost of the previous track below c
        if (f > TRACK_MIN[t] && f < TRACK_MAX[t]) v = enter + this.aCost * this.cb[c] + this.bCost * Math.abs(f - this.prior[t]) + this.gCost * Math.abs(f - this.last[t]);
        cost[t * order + c] = v; back[t * order + c] = arg;
        if (t > 0 && cost[(t - 1) * order + c] < best) { best = cost[(t - 1) * order + c]; arg = c; }
      }
    }
    let best = Infinity, c = -1;
    for (let i = 0; i < nc; i++) if (cost[(nT - 1) * order + i] < best) { best = cost[(nT - 1) * order + i]; c = i; }
    if (c < 0) return false;
    for (let t = nT - 1; t >= 0; t--) { this.pick[t] = c; c = back[t * order + c]; }
    return true;
  }
  liftedAutocorr() {
    const { fft, fr, fi, x, n, r, order, lift } = this, N = fft.n;
    fr.fill(0); fi.fill(0); for (let i = 0; i < n; i++) fr[i] = x[i];
    fft.run(fr, fi);
    for (let i = 0; i < N; i++) { fr[i] = Math.log(fr[i] * fr[i] + fi[i] * fi[i] + 1e-20); fi[i] = 0; }
    fft.run(fr, fi);                                             // real and even, so forward equals inverse times N
    for (let i = 0; i < N; i++) { fr[i] = (i < lift || i > N - lift) ? fr[i] / N : 0; fi[i] = 0; }
    fft.run(fr, fi);
    for (let i = 0; i < N; i++) { fr[i] = Math.exp(fr[i]); fi[i] = 0; }
    fft.run(fr, fi);
    for (let k = 0; k <= order; k++) r[k] = fr[k] / N;
  }
}
