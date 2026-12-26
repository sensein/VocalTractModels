/* Microphone, headphones, and the worklet. */
import { NF } from '../dsp/engine.js?v=993bd76';
import { makeProbe, measureDelay } from '../dsp/delay.js?v=993bd76';
import { engineTrial } from './design.js?v=993bd76';

const pause = ms => new Promise(r => setTimeout(r, ms));
export class AudioIO {
  /* env: the Web Audio names, replaceable in tests. */
  constructor(env = globalThis) { this.env = env; this.ctx = null; this.node = null; this.onframe = null; this.wait = null; this.ids = 0; this.delayMs = 0; }
  static async devices(env = globalThis) { const l = await env.navigator.mediaDevices.enumerateDevices(); return { inputs: l.filter(d => d.kind === 'audioinput'), outputs: l.filter(d => d.kind === 'audiooutput') }; }
  /* rate: sampling rate of the page; left out, it is the rate of the headphones, which avoids one resampling. */
  async start({ inputId, outputId, config = {}, rate = null } = {}) {
    const { env } = this; await this.stop(); this.opts = { inputId, outputId, rate };
    if (!env.navigator?.mediaDevices?.getUserMedia) throw new Error('This page has no access to a microphone. Open it over https or from http://localhost.');
    const audio = { echoCancellation: false, noiseSuppression: false, autoGainControl: false, voiceIsolation: false, channelCount: 1, latency: 0, ...(inputId ? { deviceId: { exact: inputId } } : {}) };
    this.stream = await env.navigator.mediaDevices.getUserMedia({ audio, video: false }).catch(e => { throw new Error({ NotFoundError: 'No microphone was found. Connect one, then start again.', NotAllowedError: 'The browser did not allow the microphone. Allow it for this page in the settings of the browser, then start again.', NotReadableError: 'The microphone could not be opened. Another program may be using it.' }[e.name] ?? e.message); }); const track = this.stream.getAudioTracks()[0], s = track.getSettings?.() ?? {};
    const make = r => new env.AudioContext({ latencyHint: 0, ...(outputId ? { sinkId: outputId } : {}), ...(r ? { sampleRate: r } : {}) });
    // Some browsers connect a microphone only to a context at its own rate.
    let err; for (const r of [rate, null, s.sampleRate]) { if (r === undefined) continue; try { this.ctx = make(r); this.ctx.createMediaStreamSource(this.stream).disconnect(); err = null; break; } catch (e) { err = e; await this.ctx?.close?.(); this.ctx = null; } }
    if (err) { await this.stop(); throw err; }
    if (this.ctx.sampleRate < 40000) { const r = this.ctx.sampleRate; await this.stop(); throw new Error(`The audio device runs at ${r} Hz, as Bluetooth headsets do in calls. Use wired headphones and a wired or built-in microphone.`); }
    await this.ctx.audioWorklet.addModule(new URL('../worklet/processor.js?v=993bd76', import.meta.url).href);
    this.node = new env.AudioWorkletNode(this.ctx, 'perturb', { numberOfInputs: 1, numberOfOutputs: 1, outputChannelCount: [2], channelCount: 1, channelCountMode: 'explicit', processorOptions: { config } });
    this.node.port.onmessage = m => this.message(m.data);
    this.node.onprocessorerror = () => this.fail('The audio code stopped with an error. Reload the page.');
    track.onended = () => { if (this.stream) this.fail('The microphone was disconnected. Connect it and start audio again.'); };
    this.node.connect(this.ctx.destination); await this.ctx.resume?.(); await pause(250);
    // The microphone is connected last. A browser queues microphone sound for the page, and what
    // piles up while audio starts stays in the queue as delay.
    this.connect(); await pause(150);
    // A setting that stayed on is asked for once more. The state is read again, since what counts is what the browser does.
    const KEYS = ['echoCancellation', 'noiseSuppression', 'autoGainControl', 'voiceIsolation']; if (KEYS.some(k => s[k])) { try { await track.applyConstraints({ ...audio, deviceId: undefined }); Object.assign(s, track.getSettings()); } catch { /* reported below */ } }
    const on = KEYS.filter(k => s[k]); this.agc = s.autoGainControl === undefined ? 'not reported' : s.autoGainControl ? 'on' : 'off';
    const out = outputId ? (await AudioIO.devices(env).catch(() => null))?.outputs.find(d => d.deviceId === outputId)?.label : null;
    this.device = { input: track.label, output: out || 'system default', inputSettings: s, sampleRate: this.ctx.sampleRate, userAgent: env.navigator.userAgent, ...await this.latencies() };
    this.warnings = on.length ? [`The browser kept ${on.join(', ')} on. These change the voice before this page receives it, so recordings with them are not usable.`] : [];
    return this.configure(config);
  }
  connect() { this.src?.disconnect(); this.src = this.ctx.createMediaStreamSource(this.stream); this.src.connect(this.node); }
  /* A new connection to the microphone starts with an empty queue. */
  async reconnect() { this.connect(); await pause(400); }
  /* What the browser reports, in ms; NaN where it reports nothing. */
  async latencies() {
    const t = this.stream.getAudioTracks()[0], ms = v => Number.isFinite(v) ? v * 1000 : NaN; let stat = NaN;
    try { t.stats?.resetLatency?.(); await pause(100); const v = t.stats?.toJSON?.().averageLatency ?? t.stats?.averageLatency; if (v > 0) stat = v; } catch { /* not supported */ }
    return { baseLatencyMs: ms(this.ctx?.baseLatency), outputLatencyMs: ms(this.ctx?.outputLatency), inputBufferMs: ms(t.getSettings?.().latency), inputLatencyMs: stat };
  }
  fail(msg) { this.error = msg; const w = this.wait; this.wait = null; w?.reject(new Error(msg)); this.onerror?.(msg); }
  message(m) {
    if (m.type === 'chunk') {
      if (this.wait && m.trial === this.wait.id) this.wait.chunks.push(m);
      if (m.tripped !== this.tripped) { this.tripped = m.tripped; if (m.tripped) this.ontrip?.(); }
      if (m.quanta) this.onframe?.(m.frames.subarray((m.quanta - 1) * NF, m.quanta * NF), m);
    } else if (m.type === 'end') { const w = this.wait; if (w && w.id === m.id) { this.wait = null; w.resolve({ chunks: w.chunks, events: m.events }); } }
    else if (m.type === 'voice') { if (this.wait?.id === m.id) this.onvoice?.(m); }
    else if (m.type === 'configured') { this.delayMs = m.delayMs; this.config = m.config; this.conf?.(m); this.conf = null; }
  }
  configure(config) { return new Promise(r => { this.conf = r; this.node.port.postMessage({ type: 'configure', config }); }); }
  setGain(db) { this.node?.port.postMessage({ type: 'gain', db }); }
  mute(on) { this.node?.port.postMessage({ type: 'mute', on }); }
  /* What is heard outside trials: an engine trial, or null for silence. */
  monitor(trial) { this.node?.port.postMessage({ type: 'monitor', trial }); }
  reset() { this.tripped = false; this.node?.port.postMessage({ type: 'reset' }); }
  cancel() { this.node?.port.postMessage({ type: 'cancel' }); }
  record(msg) { if (this.wait) throw new Error('A recording is already running.'); const id = ++this.ids; return new Promise((resolve, reject) => { this.wait = { id, chunks: [], resolve, reject }; this.node.port.postMessage({ ...msg, id }); }); }
  /* after: what is heard once the trial is over, as for monitor(). */
  trial(def, noiseDb, after = null) { return this.record({ type: 'trial', recordMs: def.recordMs, holdMs: def.holdMs ?? 0, trial: engineTrial(def, noiseDb), after }); }
  async capture(ms) { const { chunks } = await this.record({ type: 'trial', recordMs: ms, trial: { mode: 'silent' } }); return join(chunks); }
  /* Round trip from the samples this page writes to the samples it reads, and the
     gain on the way: level in the recording minus level sent. */
  async delayTest(levelDb, count = 12) {
    const fs = this.ctx.sampleRate, { chunks } = await this.record({ type: 'delaytest', levelDb, count }), x = join(chunks), r = measureDelay(x, makeProbe(fs), fs, 450, count); delete r.runs;
    let pk = 0; for (const v of x) pk = Math.max(pk, Math.abs(v)); const total = chunks.reduce((s, c) => s + c.quanta, 0), empty = chunks.reduce((s, c) => s + (c.empty ?? 0), 0);
    return { ...r, levelDb, peak: pk, gainDb: r.ok ? 20 * Math.log10(r.amp / r.match + 1e-9) - Math.min(levelDb, this.config?.ceilingDb ?? 0) : null, gapMs: empty / total > .2 ? null : empty * 128 / fs * 1000, when: new Date().toISOString() };       // some microphones give exact zeros in silence, which are not gaps
  }
  async stop() { const st = this.stream; this.stream = null; this.wait?.reject(new Error('Audio was stopped.')); this.wait = null; this.tripped = false; this.node?.port.postMessage({ type: 'close' }); this.node?.disconnect(); this.src?.disconnect(); st?.getTracks().forEach(t => t.stop()); const c = this.ctx; this.ctx = this.node = this.src = null; try { await c?.close(); } catch { /* already closed */ } }
}
export function join(chunks) { const n = chunks.reduce((s, c) => s + c.quanta * 128, 0), x = new Float32Array(n); let a = 0; for (const c of chunks) { x.set(c.input.subarray(0, c.quanta * 128), a); a += c.quanta * 128; } return x; }

/* Searches for the shortest round trip that loses no sound. Two things are varied:
 * the sampling rate of the page, and the length of the browser's microphone queue,
 * which differs from one connection to the next and then stays. Every connection is
 * measured with four sweeps; the search ends on one within 1 ms of the shortest. */
export async function findShortest(io, start, { levelDb = -24, tries = 6, onstep = () => {} } = {}) {
  const log = [], usable = r => r.ok && !(r.gapMs > 3), look = async name => { const r = await io.delayTest(levelDb, 4), row = { setting: name, rate: io.ctx.sampleRate, ms: r.medianMs, spreadMs: r.ok ? r.maxMs - r.minMs : null, gapMs: r.gapMs, ok: usable(r) }; log.push(row); onstep(row, log); return row; };
  const first = await look('as started'); if (first.ms === null) return { ok: false, log };
  const rates = [...new Set([io.ctx.sampleRate, 48000])]; const best = new Map();
  for (const rate of rates) {
    if (rate !== io.ctx.sampleRate) { try { await io.start({ ...start, rate }); } catch { continue; } if (io.ctx.sampleRate !== rate) continue; await look(`${rate} Hz`); }
    for (let k = 0; k < 3; k++) { await io.reconnect(); await look('microphone reconnected'); }
    const v = log.filter(r => r.rate === rate && r.ok).map(r => r.ms); if (v.length) best.set(rate, Math.min(...v));
  }
  if (!best.size) return { ok: false, log };
  const [rate, low] = [...best].sort((a, b) => a[1] - b[1])[0]; if (io.ctx.sampleRate !== rate) { await io.start({ ...start, rate }); await look(`${rate} Hz`); }
  let goal = low; for (let k = 0; k < tries && !(log.at(-1).ok && log.at(-1).ms <= goal + 1); k++) { await io.reconnect(); const r = await look('microphone reconnected'); if (r.ok) goal = Math.min(goal, r.ms); }
  return { ok: true, log, rate, beforeMs: first.ms };
}
