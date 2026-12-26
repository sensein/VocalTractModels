/* Real-time perturbation engine. One instance runs in the AudioWorklet, and the
 * same code runs in Node for the tests.
 *
 * Signal path at the device rate, with no resampling of what is heard:
 *   microphone > look-ahead delay > F1 and F2 filters > pitch shift (optional)
 *   > level match > output gain > masking noise > limiter > headphones
 * Analysis path at about 16 kHz (or 12 kHz): low-pass, decimate, track formants and F0.
 *
 * The formant filters follow Audapter (Audapter.cpp, formantShiftFilter;
 * Apache License 2.0): for each formant, a zero pair at the tracked frequency
 * and a pole pair at the shifted one, with the same radius. The threshold on
 * level and on the ratio of the levels before and after pre-emphasis also
 * follows Audapter. The rest is written for this project.
 */
import { FormantTracker } from './formants.js?v=ab72a07';
import { PitchTracker, PitchShifter } from './pitch.js?v=ab72a07';

export const FRAME_FIELDS = ['sample', 'level_db', 'preemph_ratio', 'voiced', 'f0', 'f1', 'f2', 'f1_heard', 'f2_heard',
  'cents', 'state', 'gain_db', 'limiter_db', 'bw1', 'bw2', 'heard_level_db'];
export const NF = FRAME_FIELDS.length;
/* state: 0 waiting for voice, 1 level above threshold and not yet held,
   2 voice on without shift, 3 shift on, 4 shift over, 5 voice ended. */

export const DEFAULTS = {
  analysisHz: 16000, order: 17, winMs: 20, liftMs: -0.65, prior: [591, 1314], avgMs: 16, lookaheadMs: 0,
  thresholdDb: -50, ratioThreshold: 1.3, levelTauMs: 8, holdMs: 20, offMs: 80,
  restartMs: 250,                          // a sound shorter than this, before the shift, was not the voice; the trial waits again
  f0Floor: 70, f0Ceil: 400, pitchPath: false, pitchDelayMs: 0, levelMatch: true,
  gainDb: -30, ceilingDb: -12, gainRampMs: 300, extraDelayMs: 0, noiseSeed: 1,
  gateDb: null, gateRangeDb: -20,          // microphone level below which the voice path is lowered between words; null is off
};
/* A trial. Times are in ms after voice onset. `whole` applies the shift to
   every voiced frame of the trial, from the first one and also after pauses. */
export const NO_SHIFT = { f1: 0, f2: 0, unit: 'ratio', cents: 0, onsetMs: 0, durMs: Infinity, rampMs: 0, whole: true };

const db = v => 20 * Math.log10(v + 1e-9), lin = d => Math.pow(10, d / 20);
const mel = f => 1127.01048 * Math.log(1 + f / 700), unmel = m => (Math.exp(m / 1127.01048) - 1) * 700;

class Biquad {                            // direct form II transposed
  constructor() { this.b0 = 1; this.b1 = 0; this.b2 = 0; this.a1 = 0; this.a2 = 0; this.s1 = 0; this.s2 = 0; }
  run(x) { const y = this.b0 * x + this.s1; this.s1 = this.b1 * x - this.a1 * y + this.s2; this.s2 = this.b2 * x - this.a2 * y; return y; }
  lowpass(fs, f, q) { const w = 2 * Math.PI * f / fs, c = Math.cos(w), al = Math.sin(w) / (2 * q), a0 = 1 + al; this.b0 = this.b2 = (1 - c) / 2 / a0; this.b1 = (1 - c) / a0; this.a1 = -2 * c / a0; this.a2 = (1 - al) / a0; return this; }
}

export class Engine {
  constructor(fs, cfg = {}) {
    this.fs = fs; this.M = Math.max(1, Math.round(fs / (cfg.analysisHz ?? DEFAULTS.analysisHz))); this.fa = fs / this.M;
    this.aa = [0.5176, 0.7071, 1.9319].map(q => new Biquad().lowpass(fs, Math.min(6800, this.fa * 0.43), q));
    this.mask = 8191; this.raw = new Float64Array(8192); this.pre = new Float64Array(8192); this.na = 0; this.ph = 0;
    this.lb = new Float64Array(32768); this.ld = 32767;          // look-ahead and added delay
    this.z = [new Biquad(), new Biquad()];                       // F1 and F2 filters
    this.n = 0; this.frame = new Float64Array(NF);
    this.noise = [new Biquad(), 0, 0]; this.test = null; this.silent = false; this.open = 1;
    this.configure(cfg); this.setTrial(NO_SHIFT); this.noiseSample();     // the noise is scaled here, not in the audio callback
  }
  configure(cfg) {
    const c = this.c = { ...DEFAULTS, ...this.c, ...cfg };
    this.trk = new FormantTracker({ fs: this.fa, order: c.order, winMs: c.winMs, liftMs: c.liftMs, prior: c.prior, avgMs: c.avgMs, hopMs: 128 / this.fs * 1000 });
    this.f0t = new PitchTracker({ fs: this.fa, floor: c.f0Floor, ceil: c.f0Ceil });
    this.look = Math.round(c.lookaheadMs * this.fs / 1000);
    this.extra = Math.round(c.extraDelayMs * this.fs / 1000);
    const pd = c.pitchDelayMs || 500 / c.f0Floor + 0.3;          // half the longest period, plus interpolation margin
    this.psh = c.pitchPath ? new PitchShifter({ fs: this.fs, base: pd * this.fs / 1000 }) : null;
    this.center = Math.round(c.winMs / 2 * this.fa / 1000);
    this.lev = 0; this.levP = 0; this.eIn = 1e-9; this.eOut = 1e-9; this.match = 1;
    this.thr = lin(c.thresholdDb); this.gate ??= 1; this.idle = 0; this.since = 0; this.gain = this.gain ?? 0; this.target = lin(c.gainDb); this.lim = 1; this.limHeavy = 0;
    this.r48 = new Float64Array([0.98, 0.98]); this.phi = new Float64Array([0.07, 0.17]); this.psi = new Float64Array([0.07, 0.17]);
    this.sh = new Float64Array(2); this.tripped = this.tripped ?? false;
    this.setNoise({ mode: 'voice', noiseDb: -Infinity }); this.seed = (c.noiseSeed >>> 0) || 1;
  }
  /* Delay from microphone samples to headphone samples inside this code. */
  get delayMs() { return (this.look + this.extra + (this.psh ? this.psh.base : 0)) / this.fs * 1000; }
  /* Silences everything that leaves the engine: voice, noise, and test sweeps. */
  mute(on) { this.silent = !!on; }
  setGain(d) { this.c.gainDb = d; this.target = lin(d); }
  /* mode: voice, voice+noise, noise (voice off), speech-noise (noise follows the
     level of speech), or silent. noiseDb: noise level in dB full scale. */
  setNoise({ mode = 'voice', noiseDb = -Infinity }) {
    this.mode = mode; this.noiseAmp = noiseDb > -200 ? lin(noiseDb) : 0;
    this.tv = mode === 'voice' || mode === 'voice+noise' ? 1 : 0; this.tn = mode === 'voice+noise' || mode === 'noise' || mode === 'speech-noise' ? 1 : 0;
    this.gv ??= this.tv; this.gn ??= this.tn;                    // current gains; they reach the targets within about 20 ms
  }
  setTrial(t) {
    this.t = { ...NO_SHIFT, ...t }; this.setNoise(this.t); this.state = 0; this.held = 0; this.quiet = 0; this.amt = 0;
    this.voiceOnset = -1; this.shiftOnset = -1; this.shiftOffset = -1; this.voiceOffset = -1; this.trialStart = this.n; this.restarts = 0;
  }
  reset() { this.tripped = false; this.lim = 1; this.limHeavy = 0; }
  rand() { let s = this.seed; s ^= s << 13; s >>>= 0; s ^= s >>> 17; s ^= s << 5; s >>>= 0; this.seed = s; return s / 4294967296; }
  /* Speech-shaped noise of unit level: flat to about 500 Hz, then falling. */
  noiseSample() {
    const g = Math.sqrt(-2 * Math.log(this.rand() + 1e-12)) * Math.cos(2 * Math.PI * this.rand());
    const k = this.k1 ??= 1 - Math.exp(-2 * Math.PI * 500 / this.fs), k2 = this.k2 ??= 1 - Math.exp(-2 * Math.PI * 3000 / this.fs), h = this.k3 ??= 1 - Math.exp(-2 * Math.PI * 100 / this.fs);
    this.q1 = (this.q1 ?? 0) + k * (g - (this.q1 ?? 0)); this.q2 = (this.q2 ?? 0) + k2 * (this.q1 - (this.q2 ?? 0)); this.q3 = (this.q3 ?? 0) + h * (this.q2 - (this.q3 ?? 0));
    if (!this.nrm) { this.nrm = 1; let e = 0; for (let i = 0; i < 48000; i++) { const v = this.noiseSample(); if (i > 4800) e += v * v; } this.nrm = 1 / Math.sqrt(e / 43200); }
    return (this.q2 - this.q3) * this.nrm;
  }
  shifted(f, v) { const u = this.t.unit; return u === 'hz' ? f + v : u === 'mel' ? unmel(mel(f) + v) : f * (1 + v); }

  /* input, output: arrays of the same length (one render quantum). */
  process(input, output) {
    const N = input.length, { fs, M, t } = this;
    if (this.test) return this.runTest(input, output);
    let eo = 0, en = 0;
    // --- analysis on the newest samples
    let pk = 0;
    for (let i = 0; i < N; i++) {
      const v = input[i]; this.lb[(this.n + i) & this.ld] = v; const av = Math.abs(v); if (av > pk) pk = av;
      const s = this.aa[2].run(this.aa[1].run(this.aa[0].run(v)));
      if (++this.ph >= M) {
        this.ph = 0; const q = this.na & this.mask, last = this.raw[(this.na - 1) & this.mask];
        this.raw[q] = s; const p = s - 0.98 * last; this.pre[q] = p; this.na++; this.f0t.push(s); eo += s * s; en += p * p;
      }
    }
    const m = N / M, al = 1 - Math.exp(-N / fs * 1000 / this.c.levelTauMs);
    this.lev += al * (eo / m - this.lev); this.levP += al * (en / m - this.levP);
    const level = Math.sqrt(this.lev), ratio = level / Math.sqrt(this.levP + 1e-20);
    const above = level > this.thr, voiced = above && ratio > (level > 2 * this.thr ? this.c.ratioThreshold / 1.3 : this.c.ratioThreshold);
    let f0 = 0;
    if (voiced) {
      let w = 0; for (let i = 0; i < 40; i++) { const v = this.raw[(this.na - this.center - 20 + i) & this.mask]; w += v * v; }
      f0 = this.f0t.estimate(this.raw, this.mask, this.na); this.trk.process(this.pre, this.mask, this.na, Math.sqrt(w / 40), f0);
    } else { if (this.trk.hn) this.trk.reset(); this.f0t.prev = 0; this.f0t.f0 = 0; }

    // --- trial events
    const ms = N / fs * 1000;
    if (voiced) { this.held += ms; this.quiet = 0; } else { this.quiet += ms; if (this.state <= 1) this.held = 0; }
    if (this.state <= 1) {
      if (this.held >= this.c.holdMs) { this.voiceOnset = this.n + N - Math.round(this.held * fs / 1000); this.state = 2; }
      else this.state = voiced ? 1 : 0;
    }
    if (this.state >= 2 && this.state < 5) {
      const since = (this.n - this.voiceOnset) / fs * 1000;
      if (this.state === 2 && since >= t.onsetMs) { this.state = 3; }
      if (this.state === 3 && since >= t.onsetMs + t.durMs) { this.state = 4; this.shiftOffset = this.n; }
      if (this.quiet >= this.c.offMs) {
        const end = this.n + N - Math.round(this.quiet * fs / 1000);
        if (this.state === 2 && !t.whole && (end - this.voiceOnset) / fs * 1000 < this.c.restartMs) { this.state = 0; this.held = 0; this.voiceOnset = -1; this.restarts++; }
        else { this.voiceOffset = end; if (this.state === 3) this.shiftOffset = this.n; this.state = 5; }
      }
    }
    const any = t.f1 !== 0 || t.f2 !== 0 || t.cents !== 0;
    const on = any && (t.whole || this.state === 3), goal = on ? 1 : 0;
    if (on && voiced && this.shiftOnset < 0 && (!t.whole || this.trk.ok)) this.shiftOnset = this.n;
    const step = t.rampMs > 0 && !t.whole ? ms / t.rampMs : 1;
    this.amt += Math.max(-step, Math.min(step, goal - this.amt));

    // --- formant filters: coefficients move linearly within the quantum
    const { r48, phi, psi } = this, g = 2 * Math.PI / fs; let F1 = 0, F2 = 0, H1 = 0, H2 = 0;
    const p0 = phi[0], p1 = phi[1], q0 = psi[0], q1 = psi[1], r0 = r48[0], r1 = r48[1];
    if (voiced && this.trk.ok) {
      F1 = this.trk.f[0]; F2 = this.trk.f[1];
      H1 = t.f1 && this.amt ? Math.max(120, this.shifted(F1, t.f1 * this.amt)) : F1; H2 = t.f2 && this.amt ? this.shifted(F2, t.f2 * this.amt) : F2;
      if (H2 < H1 + 80) { if (t.f1 && !t.f2) H1 = H2 - 80; else H2 = H1 + 80; }
      phi[0] = F1 * g; phi[1] = F2 * g; psi[0] = H1 * g; psi[1] = H2 * g;
      for (let i = 0; i < 2; i++) r48[i] = Math.exp(-Math.PI * Math.max(40, Math.min(400, this.trk.bw[i])) / fs);
    } else { psi[0] = phi[0]; psi[1] = phi[1]; }
    const D = this.look + this.extra, sh = this.psh, rat = t.cents && this.amt && voiced ? Math.pow(2, t.cents * this.amt / 1200) : 1;
    // Between words the voice path is lowered. It opens within the same quantum as the first
    // sound above the threshold, stays open for 200 ms after the last, and then closes slowly.
    let shut = 1; if (this.c.gateDb !== null) { let e = 0; for (let i = 0; i < N; i++) e += input[i] * input[i]; this.idle = 10 * Math.log10(e / N + 1e-12) > this.c.gateDb || voiced ? 0 : this.idle + ms; shut = this.idle > 200 ? lin(this.c.gateRangeDb) : 1; }
    const gateUp = 1 - Math.exp(-1 / (0.0005 * fs)), gateDown = 1 - Math.exp(-1 / (0.08 * fs));
    const gk = 1 - Math.exp(-1 / (this.c.gainRampMs / 1000 * fs)), ceil = lin(this.c.ceilingDb), rel = 1 / (0.15 * fs), hold = 0.02 * fs;
    let ein = 0, eout = 0, red = 1, eh = 0;
    const m0 = this.match; let mg = m0;
    if (this.c.levelMatch) { const w = (F1 !== H1 || F2 !== H2) ? Math.max(0.4, Math.min(2.5, Math.sqrt(this.eIn / this.eOut))) : 1; mg = m0 + 0.2 * (w - m0); if (w === 1 && Math.abs(mg - 1) < 1e-4) mg = 1; }
    this.match = mg;
    for (let i = 0; i < N; i++) {
      if ((i & 7) === 0) {
        const u = (i + 8) / N;
        for (let k = 0; k < 2; k++) {
          const f = this.z[k], r = (k ? r1 : r0) + u * (r48[k] - (k ? r1 : r0)), a = (k ? p1 : p0) + u * (phi[k] - (k ? p1 : p0)), b = (k ? q1 : q0) + u * (psi[k] - (k ? q1 : q0));
          f.b1 = -2 * r * Math.cos(a); f.b2 = r * r; f.a1 = -2 * r * Math.cos(b); f.a2 = r * r;
        }
      }
      const v = this.lb[(this.n + i - D) & this.ld]; let y = this.z[1].run(this.z[0].run(v)); ein += v * v; eout += y * y;
      y *= m0 + (mg - m0) * i / N;
      if (sh) { sh.push(y); y = sh.next(f0, rat); }
      this.gain += (this.target < this.gain ? 0.02 : gk) * (this.target - this.gain);
      y *= this.gain;
      if (this.gate !== shut) { this.gate += (shut > this.gate ? gateUp : gateDown) * (shut - this.gate); if (Math.abs(this.gate - shut) < 1e-4) this.gate = shut; } y *= this.gate;
      if (this.gv !== this.tv) { this.gv += 0.005 * (this.tv - this.gv); if (Math.abs(this.gv - this.tv) < 1e-4) this.gv = this.tv; }
      if (this.gn !== this.tn) { this.gn += 0.005 * (this.tn - this.gn); if (Math.abs(this.gn - this.tn) < 1e-4) this.gn = this.tn; }
      y *= this.gv;
      if (this.gn > 0) y += this.gn * this.noiseSample() * (this.mode === 'speech-noise' ? this.gain * level : this.noiseAmp);
      // The limiter holds for 20 ms, so that it does not follow single pitch periods, and then recovers in about 150 ms.
      const ay = Math.abs(y); if (++this.since > hold) this.lim = Math.min(1, this.lim + rel * (1 - this.lim) + 1e-7);
      if (ay * this.lim >= ceil * .97) { this.since = 0; if (ay * this.lim > ceil) this.lim = ceil / ay; }
      if (this.lim < red) red = this.lim;
      y = this.tripped ? 0 : y * this.lim; if (this.open !== (this.silent ? 0 : 1)) { this.open += this.silent ? -.01 : .001; this.open = this.open < 0 ? 0 : this.open > 1 ? 1 : this.open; } y *= this.open; eh += y * y; output[i] = y;
    }
    // Denormal numbers slow the filters after silence.
    for (const f of this.z) { if (Math.abs(f.s1) < 1e-20) f.s1 = 0; if (Math.abs(f.s2) < 1e-20) f.s2 = 0; }
    this.eIn += 0.1 * (ein / N + 1e-12 - this.eIn); this.eOut += 0.1 * (eout / N + 1e-12 - this.eOut);
    // Sound from the headphones re-entering the microphone grows without end; mute if the limiter works hard for 0.4 s.
    this.limHeavy = red < 0.35 ? this.limHeavy + ms : 0; if (this.limHeavy > 400) this.tripped = true;
    const o = this.frame;
    o[0] = this.n; o[1] = db(level); o[2] = ratio; o[3] = voiced ? 1 : 0; o[4] = f0; o[5] = F1; o[6] = F2; o[7] = H1; o[8] = H2;
    o[9] = sh && f0 > 0 ? 1200 * Math.log2(sh.applied) : 0; o[10] = this.state; o[11] = db(this.gain * mg * this.gate); o[12] = db(red); o[13] = this.trk.ok ? this.trk.bw[0] : 0; o[14] = this.trk.ok ? this.trk.bw[1] : 0;
    o[15] = 10 * Math.log10(eh / N + 1e-18); this.peak = pk;
    this.n += N; return o;
  }

  /* Round-trip test: plays short sweeps and leaves the microphone signal to be
     recorded. The caller correlates the two (see delay.js). */
  startTest({ probe, periodMs = 450, count = 12, levelDb = -30 }) {
    this.test = { probe, period: Math.round(periodMs * this.fs / 1000), count, amp: lin(Math.min(levelDb, this.c.ceilingDb)), start: this.n };
  }
  runTest(input, output) {
    const T = this.test, N = input.length; let done = false;
    for (let i = 0; i < N; i++) {
      const k = this.n + i - T.start, j = Math.floor(k / T.period), q = k - j * T.period;
      output[i] = j < T.count && q < T.probe.length ? T.probe[q] * T.amp * (this.silent || this.tripped ? 0 : 1) : 0; if (j >= T.count) done = true;
      this.lb[(this.n + i) & this.ld] = input[i];
    }
    this.frame.fill(0); this.frame[0] = this.n; this.n += N; if (done) this.test = null; return this.frame;
  }
}
