/* A simulated speaker with known behavior, between headphones and microphone.
 * It hears the headphones after `outMs`, tracks F1 and F0 of what it hears, and
 * after `neuralMs` opposes a share of the error. With `rate` above zero it also
 * carries part of its within-trial correction over to the next trial. */
import { Talker, rng } from './synth.js?v=993bd76';
import { Engine } from '../dsp/engine.js?v=993bd76';
export class Speaker {
  constructor({ fs = 48000, voice = 'low', f0 = 120, f1 = 580, f2 = 1800, f3 = 2600, outMs = 12, inMs = 10, neuralMs = 100, tauMs = 50, gain = 0.35, gainF2 = 0, gainF0 = 0.35, rate = 0, sd = 0.015, sdF0 = 0.03, noise = 1e-4, gainOut = 0.03, seed = 3 }) {
    Object.assign(this, { fs, f0, f1, f2, f3, neuralMs, tauMs, gain, gainF2, gainF0, rate, sd, sdF0, noise, gainOut }); this.t = new Talker(fs, { voice, seed, jitter: .005, shimmer: .03 }); this.r = rng(seed + 5);
    this.dOut = Math.round(outMs * fs / 1000); this.dIn = Math.round(inMs * fs / 1000); this.hb = new Float32Array(65536); this.mb = new Float32Array(65536);
    this.ear = new Engine(fs, { order: voice === 'low' ? 17 : 15, prior: [f1, f2], thresholdDb: -75, f0Floor: f0 * .65, f0Ceil: f0 * 1.6 }); this.q = Math.max(1, Math.round(neuralMs / (128 / fs * 1000)));
    this.err = new Float64Array(this.q * 3); this.k = 0; this.c = [0, 0, 0]; this.ff = 0; this.speak = null; this.log = []; this.n = 0; this.leak = 0;
  }
  gauss() { return Math.sqrt(-2 * Math.log(this.r() + 1e-12)) * Math.cos(6.283185307 * this.r()); }
  /* Speak from now + startMs for durMs. */
  utter(startMs, durMs) { this.speak = { a: this.n + startMs * this.fs / 1000, b: this.n + (startMs + durMs) * this.fs / 1000, v: 1 + this.sd * this.gauss(), p: 1 + this.sdF0 * this.gauss(), w: 0.03 * (this.r() + 0.5), sum: 0, m: 0 }; this.err.fill(0); this.c = [0, 0, 0]; this.dr = 0; }
  fall(s) { return 1 + s.w * (0.5 - (this.n - s.a) / (s.b - s.a)); }                     // pitch declines by 1.5 to 4.5% over an utterance
  finish() { if (this.speak?.m) this.ff += this.rate * this.speak.sum / this.speak.m; this.speak = null; }
  room = heard => {
    const { fs, hb, mb } = this, at = new Float32Array(128), out = new Float32Array(128), s = this.speak;
    for (let i = 0; i < 128; i++) { hb[(this.n + i) & 65535] = heard[i]; at[i] = hb[(this.n + i - this.dOut) & 65535]; }
    const f = this.ear.process(at, out), on = s && this.n >= s.a && this.n < s.b, target = s ? this.f1 * s.v : this.f1;
    const e1 = on && f[3] && f[5] ? f[5] / target - 1 : 0, e0 = on && f[4] ? f[4] / (this.f0 * s.p * this.fall(s)) - 1 : 0, j = this.k % this.q, e2 = on && f[3] && f[6] ? f[6] / this.f2 - 1 : 0, d1 = this.err[3 * j], d0 = this.err[3 * j + 1], d2 = this.err[3 * j + 2]; this.err[3 * j] = e1; this.err[3 * j + 1] = e0; this.err[3 * j + 2] = e2; this.k++;
    const al = 1 - Math.exp(-128 / fs * 1000 / this.tauMs); this.c[0] += al * (-this.gain * d1 - this.c[0]); this.c[1] += al * (-this.gainF0 * d0 - this.c[1]); this.c[2] += al * (-this.gainF2 * d2 - this.c[2]); if (on) { s.sum += this.c[0]; s.m++; }
    const f1 = target * (1 + this.ff + this.c[0]), f0 = s ? this.f0 * s.p * this.fall(s) * (1 + this.c[1]) : this.f0;
    const f2 = this.f2 * (1 + this.c[2]); if (on) this.log.push([this.n + this.dIn, f1, f0, f2]);
    const y = new Float32Array(128); for (let i = 0; i < 128; i++) { const t = this.n + i, a = s ? Math.max(0, Math.min(1, (t - s.a) / (.03 * fs), (s.b - t) / (.05 * fs))) : 0; mb[t & 65535] = (a ? this.t.step({ f0, f1, f2, f3: this.f3, amp: a }) * this.gainOut / 0.05 : 0) + this.leak * at[i]; y[i] = mb[(t - this.dIn) & 65535] + this.noise * this.gauss(); }
    this.n += 128; return y;
  };
}
