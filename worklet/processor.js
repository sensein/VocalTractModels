/* AudioWorklet wrapper of the engine. The page sends commands; the processor
 * returns the produced signal, the heard signal, and one row of measurements
 * per render quantum, in chunks. Trials are timed here, in samples. */
import { Engine, NF } from '../dsp/engine.js?v=993bd76';
import { makeProbe } from '../dsp/delay.js?v=993bd76';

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
  events() { const e = this.e; return { trialStart: e.trialStart, voiceOnset: e.voiceOnset, shiftOnset: e.shiftOnset, shiftOffset: e.shiftOffset, voiceOffset: e.voiceOffset, end: e.n, muted: e.tripped, restarts: e.restarts }; }
  command(c) {
    const e = this.e;
    if (c.type === 'configure') { e.configure(c.config); e.setNoise({ mode: 'silent' }); this.port.postMessage({ type: 'configured', delayMs: e.delayMs, sampleRate, config: { ...e.c } }); }
    else if (c.type === 'gain') e.setGain(c.db);
    else if (c.type === 'mute') e.mute(c.on);
    else if (c.type === 'monitor') e.setTrial(c.trial ?? { mode: 'silent' });
    else if (c.type === 'trial') { this.flush(); e.setTrial(c.trial); this.first = e.n; this.trial = { id: c.id, stop: e.n + Math.round(c.recordMs * sampleRate / 1000), hold: c.holdMs ? Math.round(c.holdMs * sampleRate / 1000) : 0, after: c.after, on: false }; }
    else if (c.type === 'cancel') this.finish();
    else if (c.type === 'delaytest') { this.flush(); const o = { periodMs: 450, count: c.count ?? 12, levelDb: c.levelDb ?? -30 }; e.startTest({ probe: makeProbe(sampleRate), ...o }); this.first = e.n; this.trial = { id: c.id, stop: e.n + Math.round((o.periodMs * o.count) * sampleRate / 1000), test: true }; }
    else if (c.type === 'reset') e.reset();
    else if (c.type === 'close') this.dead = true;
  }
  finish() { if (!this.trial) return; this.flush(); this.port.postMessage({ type: 'end', id: this.trial.id, events: this.events() }); const a = this.trial.after; this.trial = null; this.e.setTrial(a ?? { mode: 'silent' }); }
  /* A held sound: the recording ends 250 ms after the time to hold, counted from voice onset, or 300 ms after the voice. */
  follow() {
    const e = this.e, t = this.trial, ms = sampleRate / 1000; if (!t?.hold) return; const on = e.voiceOnset >= 0;
    if (on !== t.on) { t.on = on; if (on) t.stop = e.voiceOnset + t.hold + 250 * ms; else t.stop = Math.max(t.stop, e.n + 1500 * ms); this.port.postMessage({ type: 'voice', id: t.id, on, holdMs: t.hold / ms, sinceMs: on ? (e.n - e.voiceOnset) / ms : 0 }); }
    if (e.voiceOffset >= 0 && !t.over) { t.over = true; t.stop = Math.min(t.stop, e.n + 300 * ms); }
  }
  process(inputs, outputs) {
    const x = inputs[0]?.[0] ?? this.zero, y = outputs[0][0], k = this.q * 128;
    const f = this.e.process(x, y); this.i.set(x, k); this.o.set(y, k); this.f.set(f, this.q * NF); this.pk = Math.max(this.pk ?? 0, this.e.peak ?? 0); if (blank(x)) this.gap++;
    for (let c = 1; c < outputs[0].length; c++) outputs[0][c].set(y);
    if (++this.q === CHUNK) this.flush();
    this.follow(); if (this.trial && this.e.n >= this.trial.stop) this.finish();
    return !this.dead;
  }
}
registerProcessor('perturb', PerturbProcessor);
