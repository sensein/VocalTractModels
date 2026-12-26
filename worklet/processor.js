/* AudioWorklet wrapper of the engine. The page sends commands; the processor
 * returns the produced signal, the heard signal, and one row of measurements
 * per render quantum, in chunks. Trials are timed here, in samples. */
import { Engine, NF } from '../dsp/engine.js?v=037e852';
import { makeProbe } from '../dsp/delay.js?v=037e852';

/* A block of exact zeros is what a browser gives when the microphone queue ran empty. */
const blank = x => { for (let i = 0; i < x.length; i++) if (x[i] !== 0) return false; return true; };
const CHUNK = 16;                                            // quanta per message (43 ms at 48 kHz)
class PerturbProcessor extends AudioWorkletProcessor {
  constructor(options) {
    super(); this.e = new Engine(sampleRate, options.processorOptions?.config); this.e.setNoise({ mode: 'silent' });
    this.q = 0; this.trial = null; this.dead = false; this.gap = 0; this.zero = new Float32Array(128); this.alloc();
    this.port.onmessage = m => this.command(m.data);
  }
  alloc() { this.i = new Float32Array(128 * CHUNK); this.o = new Float32Array(128 * CHUNK); this.f = new Float64Array(NF * CHUNK); this.first = this.e.n; }
  flush() {
    if (!this.q) return; const n = this.q; this.q = 0; const { i, o, f, first } = this;
    this.port.postMessage({ type: 'chunk', trial: this.trial?.id ?? null, first, quanta: n, input: i, output: o, frames: f, clock: Date.now(), peak: this.pk, empty: this.gap, tripped: this.e.tripped }, [i.buffer, o.buffer, f.buffer]);
    this.pk = 0; this.gap = 0; this.alloc();
  }
  events() { const e = this.e; return { trialStart: e.trialStart, voiceOnset: e.voiceOnset, shiftOnset: e.shiftOnset, shiftOffset: e.shiftOffset, voiceOffset: e.voiceOffset, end: e.n, muted: e.tripped }; }
  command(c) {
    const e = this.e;
    if (c.type === 'configure') { e.configure(c.config); e.setNoise({ mode: 'silent' }); this.port.postMessage({ type: 'configured', delayMs: e.delayMs, sampleRate, config: { ...e.c } }); }
    else if (c.type === 'gain') e.setGain(c.db);
    else if (c.type === 'mute') e.mute(c.on);
    else if (c.type === 'monitor') e.setTrial(c.trial ?? { mode: 'silent' });
    else if (c.type === 'trial') { this.flush(); e.setTrial(c.trial); this.first = e.n; this.trial = { id: c.id, stop: e.n + Math.round(c.recordMs * sampleRate / 1000) }; }
    else if (c.type === 'cancel') this.finish();
    else if (c.type === 'delaytest') { this.flush(); const o = { periodMs: 450, count: c.count ?? 12, levelDb: c.levelDb ?? -30 }; e.startTest({ probe: makeProbe(sampleRate), ...o }); this.first = e.n; this.trial = { id: c.id, stop: e.n + Math.round((o.periodMs * o.count) * sampleRate / 1000), test: true }; }
    else if (c.type === 'reset') e.reset();
    else if (c.type === 'close') this.dead = true;
  }
  finish() { if (!this.trial) return; this.flush(); this.port.postMessage({ type: 'end', id: this.trial.id, events: this.events() }); this.trial = null; this.e.setTrial({ mode: 'silent' }); }
  process(inputs, outputs) {
    const x = inputs[0]?.[0] ?? this.zero, y = outputs[0][0], k = this.q * 128;
    const f = this.e.process(x, y); this.i.set(x, k); this.o.set(y, k); this.f.set(f, this.q * NF); this.pk = Math.max(this.pk ?? 0, this.e.peak ?? 0); if (blank(x)) this.gap++;
    for (let c = 1; c < outputs[0].length; c++) outputs[0][c].set(y);
    if (++this.q === CHUNK) this.flush();
    if (this.trial && this.e.n >= this.trial.stop) this.finish();
    return !this.dead;
  }
}
registerProcessor('perturb', PerturbProcessor);
