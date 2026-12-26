/* Runs the real worklet code in Node, faster than real time. `room` stands for
 * the world between headphones and microphone: room(heard, n) gets 128 samples
 * that were just played and returns the next 128 microphone samples. */
let Proc = null, inner_ = null;                               // a module registers its processor once
/* queue: lengths of the microphone queue, in blocks of 128, one per connection. */
export function fakeAudio(room, { fs = 48000, settings = {}, queue = [0], realtime = false } = {}) {
  const soon = globalThis.setImmediate ?? (f => setTimeout(f, 0));
  const S = { room, n: 0, stop: false, connections: 0, held: [] };
  const port = () => { const a = { onmessage: null }, b = { onmessage: null }, link = (x, y) => { x.postMessage = m => { const c = structuredClone(m); soon(() => y.onmessage?.({ data: c })); }; }; link(a, b); link(b, a); return [a, b]; };
  class AudioContext {
    constructor(o = {}) { this.sampleRate = o.sampleRate ?? fs; if (o.sampleRate && o.sampleRate !== fs) throw new Error('rate not supported'); this.baseLatency = 0.005; this.outputLatency = 0.01; this.destination = {}; S.stop = false; this.audioWorklet = { addModule: async url => {
      globalThis.sampleRate = this.sampleRate; globalThis.AudioWorkletProcessor = class { constructor() { this.port = inner_; } }; globalThis.registerProcessor = (_, P) => { Proc = P; };
      if (!Proc) await import(url); } }; }
    createMediaStreamSource() { return { connect() { S.held = Array.from({ length: queue[Math.min(S.connections++, queue.length - 1)] }, () => new Float32Array(128)); }, disconnect() {} }; } async resume() {} async close() { S.stop = true; }
  }
  class AudioWorkletNode {
    constructor(ctx, name, o) {
      const [main, inner] = port(); this.port = main; inner_ = inner; const p = new Proc(o); let heard = new Float32Array(128);
      const t0 = performance.now(), n0 = S.n, due = () => !realtime || S.n - n0 < (performance.now() - t0) * fs / 1000; const loop = () => { for (let i = 0; i < 64 && !S.stop && due(); i++) { S.held.push(S.room(heard, S.n)); const x = S.held.shift(), L = new Float32Array(128), R = new Float32Array(128); try { if (!p.process([[x]], [[L, R]])) return; } catch (e) { console.error(e); this.onprocessorerror?.(e); return; } heard = L; S.n += 128; } if (!S.stop) (realtime ? f => setTimeout(f, 5) : soon)(loop); }; soon(loop);
    }
    connect() {} disconnect() {}
  }
  const track = { label: 'Simulated microphone', getSettings: () => ({ echoCancellation: false, noiseSuppression: false, autoGainControl: false, sampleRate: fs, ...settings }), stop() {} };
  const navigator = { userAgent: 'simulation', mediaDevices: { getUserMedia: async () => ({ getAudioTracks: () => [track], getTracks: () => [track] }), enumerateDevices: async () => [{ kind: 'audioinput', deviceId: 'a', label: 'Simulated microphone' }] } };
  return { S, env: { AudioContext, AudioWorkletNode, navigator } };
}
