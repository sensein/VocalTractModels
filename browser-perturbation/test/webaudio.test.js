/* The worklet inside an independent implementation of the Web Audio API
 * (node-web-audio-api), which loads the module with its imports as a browser does. */
import test from 'node:test'; import assert from 'node:assert/strict'; import { fileURLToPath } from 'node:url';
import { OfflineAudioContext, AudioWorkletNode } from 'node-web-audio-api'; import { synth, env } from './synth.js';
test('the worklet runs a trial and returns both signals', async () => {
  const fs = 48000, n = 2 * fs, ctx = new OfflineAudioContext(2, n, fs), x = synth(fs, 2, t => ({ f0: 120, f1: 580, f2: 1800, f3: 2600, amp: env(t, .3, 1.7) }));
  await ctx.audioWorklet.addModule(fileURLToPath(new URL('../worklet/processor.js', import.meta.url))); const node = new AudioWorkletNode(ctx, 'perturb', { outputChannelCount: [2], processorOptions: { config: { gainDb: 0, ceilingDb: 0, gainRampMs: 1 } } }), got = []; node.port.onmessage = m => got.push(m.data);
  const b = ctx.createBuffer(1, n, fs), s = ctx.createBufferSource(); b.copyToChannel(x, 0); s.buffer = b; s.connect(node).connect(ctx.destination); s.start(); node.port.postMessage({ type: 'trial', id: 1, recordMs: 1900, trial: { f1: .25 } }); await new Promise(r => setTimeout(r, 200));
  const y = (await ctx.startRendering()).getChannelData(1); for (let i = 0; i < 100 && !got.some(g => g.type === 'end'); i++) await new Promise(r => setTimeout(r, 20));
  const c = got.filter(g => g.type === 'chunk' && g.trial === 1), e = got.find(g => g.type === 'end'); assert.ok(e); assert.ok(Math.abs(e.events.voiceOnset / fs - .3) < .02); const k = c.findIndex(q => q.first <= fs && q.first + 2048 > fs), i = fs - c[k].first; assert.equal(c[k].output[i], y[fs]); assert.ok(Math.abs(c[k].input[i] - x[fs]) < 1e-6); assert.notEqual(y[fs], x[fs]);
});
test('the browser check passes', async () => {
  const Ctx = class extends OfflineAudioContext { constructor(...a) { super(...a); const w = this.audioWorklet, add = w.addModule.bind(w); w.addModule = u => add(fileURLToPath(u)); } };
  Object.assign(globalThis, { OfflineAudioContext: Ctx, AudioWorkletNode }); const { check } = await import('../app/check.js'), rows = await check(); console.log(rows.map(r => `${r.name}: ${r.value}`).join('\n')); assert.ok(rows.every(r => r.ok || r.name === 'Processing time'));
});
