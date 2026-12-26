/* Delay search, sampling rates, mute, and the results of the page. */
import test from 'node:test'; import assert from 'node:assert/strict';
import { AudioIO, findShortest } from '../app/audio.js'; import { Engine } from '../dsp/engine.js'; import { fakeAudio } from './fake-audio.js'; import { Speaker } from './speaker.js'; import { synth, median } from './synth.js';
import { simulate } from './simulate.js'; import { PRESETS } from '../app/design.js'; import { analyze, summary, chart } from '../app/results.js';
test('the search ends on a short microphone queue and reports each connection', async () => {
  const sp = new Speaker({}), { env } = fakeAudio(sp.room, { queue: [5, 3, 6, 2, 5, 4, 2] }), io = new AudioIO(env); await io.start({ config: { gainDb: -30 } }); sp.leak = .3; const r = await findShortest(io, { config: { gainDb: -30 } }), last = r.log.at(-1), base = 22 + 128 / 48;
  assert.ok(r.ok); assert.ok(Math.abs(r.beforeMs - base - 5 * 128 / 48) < .1, String(r.beforeMs)); assert.ok(Math.abs(last.ms - base - 2 * 128 / 48) < .1, JSON.stringify(r.log.map(q => q.ms))); const f = await io.delayTest(-24); assert.ok(Math.abs(f.gainDb - 20 * Math.log10(.3)) < .5, String(f.gainDb)); await io.stop();
});
test('a search without a path says so', async () => { const sp = new Speaker({}), { env } = fakeAudio(sp.room), io = new AudioIO(env); await io.start({ config: {} }); const r = await findShortest(io, { config: {} }); assert.equal(r.ok, false); assert.equal(r.log.length, 1); await io.stop(); });
for (const fs of [44100, 96000]) test(`shifts are right at ${fs} Hz`, () => {
  const x = synth(fs, 2, () => ({ f0: 120, f1: 580, f2: 1800, f3: 2600 })), go = (sig, t, c = {}) => { const e = new Engine(fs, { gainDb: 0, ceilingDb: 0, ...c }), y = new Float32Array(sig.length), f1 = [], f0 = []; e.gain = 1; e.setTrial(t); for (let k = 0; k + 128 <= x.length; k += 128) { const f = e.process(sig.subarray(k, k + 128), y.subarray(k, k + 128)); if (k > fs && f[3]) { f1.push(f[5]); f0.push(f[4]); } } return { y, f1: median(f1), f0: median(f0), d: e.delayMs }; };
  const a = go(x, {}), b = go(go(x, { f1: .25 }).y, {}), c = go(go(x, { cents: 100 }, { pitchPath: true }).y, {}); assert.ok(Math.abs(a.f1 / 580 - 1) < .04, String(a.f1)); assert.ok(Math.abs(b.f1 / a.f1 - 1.25) < .03, String(b.f1 / a.f1)); assert.ok(Math.abs(1200 * Math.log2(c.f0 / a.f0) - 100) < 3);
});
test('mute silences voice, noise, and sweeps', () => {
  const fs = 48000, e = new Engine(fs, { gainDb: 0, ceilingDb: 0 }), x = synth(fs, 1, () => ({ f0: 120, f1: 580, f2: 1800, f3: 2600 })), y = new Float32Array(128); const top = () => { let p = 0; for (let k = 0; k + 128 <= x.length; k += 128) { e.process(x.subarray(k, k + 128), y); if (k > 9600) for (const v of y) p = Math.max(p, Math.abs(v)); } return p; };
  e.setTrial({ mode: 'voice+noise', noiseDb: -20 }); assert.ok(top() > .05); e.mute(true); assert.equal(top(), 0); e.startTest({ probe: new Float32Array(100).fill(1), levelDb: -10 }); assert.equal(top(), 0); e.test = null; e.mute(false); assert.ok(top() > .05);
});
test('results in the page recover the response of a simulated speaker', async () => {
  const d = structuredClone(PRESETS['F1 within trials']); d.blocks = 6; const r = await simulate(d, { gain: .35 }), R = await analyze(r.done, r.meta), Q = summary(r.done, r.meta, 24), G = R.groups; assert.equal(Q.usable, 24); assert.ok(Math.abs(G.all.comp300 - 31) < 4, String(G.all.comp300)); assert.ok(Math.abs(G.up.comp300 - G.down.comp300) < 7); assert.ok(Math.abs(G.all.latencyMs - 108) < 15, String(G.all.latencyMs)); assert.match(chart(R).svg, /class="curve up"/);
  r.done[0].voiceOnset = null; r.done[1].peak = 1; r.done[2].muted = true; const q = summary(r.done, { ...r.meta, deviceDelay: null }, 24); assert.equal(q.usable, 21); assert.equal(q.count.silent, 1); assert.equal(q.count.loud, 1); assert.equal(q.count.muted, 1); assert.equal(q.notes.length, 1);
});
test.after(() => setTimeout(() => process.exit(process.exitCode ?? 0), 200));
