/* Fundamental frequency estimate and pitch shift, written for this project.
 *
 * PitchTracker: normalized cross-correlation, coarse at a quarter of the
 * analysis rate and refined at the full analysis rate.
 *
 * PitchShifter: the output is the input read through a delay that changes once
 * per pitch cycle by the difference between the shifted and the measured
 * period, with a crossfade. Cycles are repeated or omitted, not resampled, so
 * formants keep their produced values. The purpose is that of Audapter's
 * time-domain shifter (cycle-by-cycle editing), but no code is shared. With no
 * shift the output is the input delayed by exactly `base` samples.
 */
export class PitchTracker {
  constructor({ fs, floor = 70, ceil = 400 }) {
    this.fs = fs; this.floor = floor; this.ceil = ceil;
    this.fc = fs / 4; this.N = 1024; this.b = new Float64Array(this.N); this.n = 0;        // coarse ring
    this.lo = Math.max(2, Math.floor(this.fc / ceil)); this.hi = Math.ceil(this.fc / floor);
    this.W = Math.round(Math.max(1.5 / floor, 0.012) * this.fc);
    this.c = new Float64Array(this.hi + 2);
    // Two one-pole pairs as a low-pass near 900 Hz before the coarse decimation.
    this.k = 1 - Math.exp(-2 * Math.PI * 1100 / fs); this.z = new Float64Array(4); this.ph = 0;
    this.f0 = 0; this.corr = 0; this.prev = 0;
  }
  push(v) {
    const z = this.z, k = this.k; z[0] += k * (v - z[0]); z[1] += k * (z[0] - z[1]); z[2] += k * (z[1] - z[2]); z[3] += k * (z[2] - z[3]);
    if (++this.ph === 4) { this.ph = 0; this.b[this.n & 1023] = z[3]; this.n++; }
  }
  static ncc(b, mask, end, lag, W) {
    let xy = 0, xx = 0, yy = 0;
    for (let i = end - W; i < end; i++) { const x = b[i & mask], y = b[(i - lag) & mask]; xy += x * y; xx += x * x; yy += y * y; }
    return xy / Math.sqrt(xx * yy + 1e-24);
  }
  /* raw: ring of samples at the analysis rate. Returns F0 in Hz, or 0. */
  estimate(raw, mask, end) {
    const { b, c, lo, hi, W, n } = this;
    if (n < W + hi + 2) return this.f0 = 0;
    let max = 0; for (let l = lo - 1; l <= hi + 1; l++) { c[l] = PitchTracker.ncc(b, 1023, n, l, W); if (l >= lo && l <= hi && c[l] > max) max = c[l]; }
    this.corr = max; if (max < 0.5) { this.prev = 0; return this.f0 = 0; }
    // Heights are interpolated: a period between two coarse samples would otherwise lose to its double.
    const peak = l => { const q = c[l - 1] - 2 * c[l] + c[l + 1]; return q < 0 ? c[l] - (c[l - 1] - c[l + 1]) ** 2 / (8 * q) : c[l]; };
    let best = -1, score = -1, top = max;
    for (let l = lo; l <= hi; l++) if (c[l] >= c[l - 1] && c[l] >= c[l + 1]) top = Math.max(top, peak(l));
    for (let l = lo; l <= hi; l++) if (c[l] >= c[l - 1] && c[l] >= c[l + 1] && peak(l) > 0.85 * top) {
      let s = peak(l) - 0.1 * l / 57;                                 // prefers the shortest period among near equals
      if (this.prev) s -= 0.25 * Math.min(1, Math.abs(Math.log2(l / this.prev)) * 2);
      if (s > score) { score = s; best = l; }
    }
    if (best < 0) return this.f0 = 0;
    const Wf = Math.round(W * 4 * 0.8), L = best * 4; let m = -2, arg = L, m0 = 0, m1 = 0, was = -2;
    for (let l = L - 5; l <= L + 5; l++) { const v = PitchTracker.ncc(raw, mask, end, l, Wf); if (v > m) { m = v; arg = l; m0 = was; m1 = -3; } else if (m1 === -3) m1 = v; was = v; }
    let d = 0; if (m0 > -2 && m1 > -2) { const q = m0 - 2 * m + m1; if (q < 0) d = 0.5 * (m0 - m1) / q; }
    const lag = arg + (Math.abs(d) < 1 ? d : 0); this.prev = lag / 4; this.corr = m;
    return this.f0 = this.fs / lag;
  }
}

export class PitchShifter {
  /* base: delay in samples; it must be at least half the longest period. */
  constructor({ fs, base }) {
    this.fs = fs; this.base = Math.round(base); this.mask = 16383; this.x = new Float64Array(16384); this.n = 0;
    this.d0 = this.base; this.d1 = this.base; this.len = Math.round(0.004 * fs); this.pos = 0; this.seg = 0;
    this.applied = 1;
  }
  read(t) {                              // cubic Lagrange interpolation at input time t
    const i = Math.floor(t), u = t - i, x = this.x, m = this.mask;
    if (u < 1e-9) return x[i & m];
    const a = x[(i - 1) & m], b = x[i & m], c = x[(i + 1) & m], d = x[(i + 2) & m];
    return -u * (u - 1) * (u - 2) / 6 * a + (u + 1) * (u - 1) * (u - 2) / 2 * b - (u + 1) * u * (u - 2) / 2 * c + (u + 1) * u * (u - 1) / 6 * d;
  }
  /* Best period near T: compares the last cycle with the one before it. */
  refine(T) {
    const { x, mask, n } = this, W = Math.round(Math.min(T, 0.006 * this.fs)), R = Math.max(2, Math.round(0.03 * T)), c = Math.round(T);
    let best = -2, arg = c, l = 0, r = 0, was = -2, next = false;
    for (let q = c - R; q <= c + R; q++) {
      const v = PitchTracker.ncc(x, mask, n, q, W);
      if (v > best) { best = v; arg = q; l = was; next = true; } else if (next) { r = v; next = false; }
      was = v;
    }
    const q = l - 2 * best + r, d = l > -2 && q < 0 ? 0.5 * (l - r) / q : 0;
    return Math.abs(d) < 1 ? arg + d : arg;
  }
  plan(f0, ratio) {
    this.d0 = this.d1; this.pos = 0; const { fs, base } = this;
    if (!(f0 > 0)) {                      // no pitch: go back to the base delay
      this.len = Math.round(0.004 * fs); this.d1 = base; this.applied = 1; return;
    }
    let T = fs / f0;
    if (ratio === 1 && this.d0 === base) { this.len = Math.round(T); this.applied = 1; return; }
    T = this.refine(T);
    let Tn = T / ratio;
    if (ratio === 1) {                    // after a shift: return to the base delay in small steps (under 1% of a period)
      const e = base - this.d0, k = Math.round(e / T); let d = this.d0 + k * T; const r = base - d;
      d += Math.max(-0.008 * T, Math.min(0.008 * T, r)); this.d1 = Math.abs(base - d) < 1e-6 ? base : d; if (this.d1 < 2) this.d1 = this.d0;
      this.len = Math.round(T); this.applied = 1; return;
    }
    let d = this.d0 + Tn - T;             // one cycle consumed for one produced
    const k = Math.round((base - d) / T); d += k * T; if (d < 2) d += T;
    this.d1 = d; this.len = Math.max(16, Math.round(Tn)); this.applied = ratio;
  }
  push(v) { this.x[this.n & this.mask] = v; this.n++; }
  /* One output sample for the newest input sample. */
  next(f0, ratio) {
    if (this.pos >= this.len) this.plan(f0, ratio);
    const t = this.n - 1; let y;
    if (this.d0 === this.d1) y = this.read(t - this.d0);
    else { const w = 0.5 - 0.5 * Math.cos(Math.PI * (this.pos + 0.5) / this.len); y = (1 - w) * this.read(t - this.d0) + w * this.read(t - this.d1); }
    this.pos++; return y;
  }
}
