/* Microphone, headphones, and the worklet. */
import { NF } from '../dsp/engine.js';
import { makeProbe, measureDelay } from '../dsp/delay.js';
import { engineTrial } from './design.js';

export class AudioIO {
  /* env: the Web Audio names, replaceable in tests. */
  constructor(env = globalThis) { this.env = env; this.ctx = null; this.node = null; this.onframe = null; this.wait = null; this.ids = 0; this.delayMs = 0; this.recent = []; }
  static async devices(env = globalThis) { const l = await env.navigator.mediaDevices.enumerateDevices(); return { inputs: l.filter(d => d.kind === 'audioinput'), outputs: l.filter(d => d.kind === 'audiooutput') }; }
  async start({ inputId, outputId, config = {} } = {}) {
    const { env } = this; await this.stop();
    if (!env.navigator?.mediaDevices?.getUserMedia) throw new Error('This page has no access to a microphone. Open it over https or from http://localhost.');
    const audio = { echoCancellation: false, noiseSuppression: false, autoGainControl: false, channelCount: 1, latency: 0, ...(inputId ? { deviceId: { exact: inputId } } : {}) };
    this.stream = await env.navigator.mediaDevices.getUserMedia({ audio, video: false }).catch(e => { throw new Error({ NotFoundError: 'No microphone was found. Connect one, then start again.', NotAllowedError: 'The browser did not allow the microphone. Allow it for this page in the settings of the browser, then start again.', NotReadableError: 'The microphone could not be opened. Another program may be using it.' }[e.name] ?? e.message); }); const track = this.stream.getAudioTracks()[0];
    const make = o => new env.AudioContext({ latencyHint: 0, ...(outputId ? { sinkId: outputId } : {}), ...o });
    try { this.ctx = make({ sampleRate: 48000 }); this.src = this.ctx.createMediaStreamSource(this.stream); }
    catch { await this.ctx?.close?.(); this.ctx = make({}); this.src = this.ctx.createMediaStreamSource(this.stream); }    // some browsers accept only the rate of the device
    if (this.ctx.sampleRate < 40000) { const r = this.ctx.sampleRate; await this.stop(); throw new Error(`The audio device runs at ${r} Hz, as Bluetooth headsets do in calls. Use wired headphones and a wired or built-in microphone.`); }
    await this.ctx.audioWorklet.addModule(new URL('../worklet/processor.js', import.meta.url).href);
    this.node = new env.AudioWorkletNode(this.ctx, 'perturb', { numberOfInputs: 1, numberOfOutputs: 1, outputChannelCount: [2], channelCount: 1, channelCountMode: 'explicit', processorOptions: { config } });
    this.node.port.onmessage = m => this.message(m.data);
    this.node.onprocessorerror = () => this.fail('The audio code stopped with an error. Reload the page.');
    this.src.connect(this.node); this.node.connect(this.ctx.destination); await this.ctx.resume?.();
    const s = track.getSettings?.() ?? {}, on = ['echoCancellation', 'noiseSuppression', 'autoGainControl'].filter(k => s[k]);
    this.device = { input: track.label, inputSettings: s, sampleRate: this.ctx.sampleRate, baseLatencyMs: (this.ctx.baseLatency ?? NaN) * 1000, outputLatencyMs: (this.ctx.outputLatency ?? NaN) * 1000, userAgent: env.navigator.userAgent };
    this.warnings = on.length ? [`The browser kept ${on.join(', ')} on. These change the voice before this page receives it, so recordings with them are not usable.`] : [];
    return this.configure(config);
  }
  fail(msg) { this.error = msg; const w = this.wait; this.wait = null; w?.reject(new Error(msg)); this.onerror?.(msg); }
  message(m) {
    if (m.type === 'chunk') {
      if (this.wait && m.trial === this.wait.id) this.wait.chunks.push(m);
      if (m.quanta) this.onframe?.(m.frames.subarray((m.quanta - 1) * NF, m.quanta * NF), m);
    } else if (m.type === 'end') { const w = this.wait; if (w && w.id === m.id) { this.wait = null; w.resolve({ chunks: w.chunks, events: m.events }); } }
    else if (m.type === 'configured') { this.delayMs = m.delayMs; this.config = m.config; this.conf?.(m); this.conf = null; }
  }
  configure(config) { return new Promise(r => { this.conf = r; this.node.port.postMessage({ type: 'configure', config }); }); }
  setGain(db) { this.node.port.postMessage({ type: 'gain', db }); }
  /* What is heard outside trials: an engine trial, or null for silence. */
  monitor(trial) { this.node?.port.postMessage({ type: 'monitor', trial }); }
  reset() { this.node?.port.postMessage({ type: 'reset' }); }
  cancel() { this.node?.port.postMessage({ type: 'cancel' }); }
  record(msg) { if (this.wait) throw new Error('A recording is already running.'); const id = ++this.ids; return new Promise((resolve, reject) => { this.wait = { id, chunks: [], resolve, reject }; this.node.port.postMessage({ ...msg, id }); }); }
  trial(def, noiseDb) { return this.record({ type: 'trial', recordMs: def.recordMs, trial: engineTrial(def, noiseDb) }); }
  async capture(ms) { const { chunks } = await this.record({ type: 'trial', recordMs: ms, trial: { mode: 'silent' } }); return join(chunks); }
  /* Round trip from the samples this page writes to the samples it reads. */
  async delayTest(levelDb) { const fs = this.ctx.sampleRate, { chunks } = await this.record({ type: 'delaytest', levelDb }); const r = measureDelay(join(chunks), makeProbe(fs), fs); delete r.runs; return { ...r, levelDb, returnDb: 20 * Math.log10(r.amp + 1e-9) - levelDb, when: new Date().toISOString() }; }
  async stop() { this.wait?.reject(new Error('Audio was stopped.')); this.wait = null; this.node?.port.postMessage({ type: 'close' }); this.node?.disconnect(); this.src?.disconnect(); this.stream?.getTracks().forEach(t => t.stop()); const c = this.ctx; this.ctx = this.node = this.src = this.stream = null; try { await c?.close(); } catch { /* already closed */ } }
}
export function join(chunks) { const n = chunks.reduce((s, c) => s + c.quanta * 128, 0), x = new Float32Array(n); let a = 0; for (const c of chunks) { x.set(c.input.subarray(0, c.quanta * 128), a); a += c.quanta * 128; } return x; }
