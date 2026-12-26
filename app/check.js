/* Runs the worklet of this page in this browser on a synthetic voice, without
 * microphone or sound, and measures the shifts in the returned signal. */
import { Engine, NF, FRAME_FIELDS } from '../dsp/engine.js?v=ab72a07';
import { synth, env, median } from '../test/synth.js?v=ab72a07';

const FS = 48000, DUR = 3, F1 = FRAME_FIELDS.indexOf('f1'), F0 = FRAME_FIELDS.indexOf('f0'), V = FRAME_FIELDS.indexOf('voiced');
const url = new URL('../worklet/processor.js?v=ab72a07', import.meta.url).href, wait = ms => new Promise(r => setTimeout(r, ms));
/* Median F1 and F0 of a signal between 1 and 2.4 s. */
function measure(x) { const e = new Engine(FS), y = new Float32Array(128), a = [], b = []; for (let k = 0; k + 128 <= x.length; k += 128) { const f = e.process(x.subarray(k, k + 128), y); if (k > FS && k < 2.4 * FS && f[V]) { a.push(f[F1]); b.push(f[F0]); } } return { f1: median(a), f0: median(b) }; }
async function run(x, trial, pitchPath = false) {
  const n = DUR * FS, ctx = new OfflineAudioContext(2, n, FS); await ctx.audioWorklet.addModule(url);
  const node = new AudioWorkletNode(ctx, 'perturb', { outputChannelCount: [2], processorOptions: { config: { gainDb: 0, ceilingDb: 0, gainRampMs: 1, pitchPath } } }), got = []; node.port.onmessage = m => got.push(m.data);
  const b = ctx.createBuffer(1, n, FS), s = ctx.createBufferSource(); b.copyToChannel(x, 0); s.buffer = b; s.connect(node).connect(ctx.destination); s.start();
  node.port.postMessage({ type: 'trial', id: 1, recordMs: 2900, trial }); await wait(200);
  const t = performance.now(), y = (await ctx.startRendering()).getChannelData(0), ms = performance.now() - t;
  for (let i = 0; i < 100 && !got.some(g => g.type === 'end'); i++) await wait(20);
  const end = got.find(g => g.type === 'end'); if (!end) throw new Error('The audio code returned no trial.');
  return { y, load: ms / (DUR * 1000), onset: end.events.voiceOnset / FS * 1000 };
}
export async function check() {
  const x = synth(FS, DUR, t => ({ f0: 120, f1: 580, f2: 1800, f3: 2600, amp: env(t, .3, 2.7) })), rows = [], none = await run(x, {}), base = measure(none.y), out = (name, value, ok) => rows.push({ name, value, ok });
  out('Voice onset found (300 ms)', `${none.onset.toFixed(0)} ms`, Math.abs(none.onset - 300) < 20);
  let d = 0; for (let i = 0; i < x.length; i++) d = Math.max(d, Math.abs(x[i] - none.y[i])); out('Output equals input without a shift', d < 1e-3 ? 'yes' : `differs by ${d.toFixed(3)}`, d < 1e-3);
  const up = await run(x, { f1: .25 }), r = (measure(up.y).f1 / base.f1 - 1) * 100; out('F1 shift of 25%', `${r.toFixed(1)}%`, Math.abs(r - 25) < 3);
  const p = await run(x, { cents: 100 }, true), c = 1200 * Math.log2(measure(p.y).f0 / base.f0); out('Pitch shift of 100 cents', `${c.toFixed(1)} cents`, Math.abs(c - 100) < 5);
  // Delay inside the page: the lag at which output matches input best.
  const lag = y => { let best = 0, at = 0; for (let d = 0; d < 960; d++) { let s = 0; for (let i = 48000; i < 72000; i += 2) s += x[i - d] * y[i]; if (s > best) { best = s; at = d; } } return at / FS * 1000; }, still = await run(x, {}, true), dp = lag(still.y), want = 500 / 70 + .3;
  out('Delay added to formant shifts (0 ms)', `${lag(none.y).toFixed(1)} ms`, lag(none.y) === 0); out('Delay added to pitch shifts at the lowest pitch floor, 70 Hz', `${dp.toFixed(1)} ms`, Math.abs(dp - want) < .1);
  const load = Math.max(none.load, up.load, p.load) * 100; out('Processing time', `${load.toFixed(1)}% of real time`, load < 40);
  return rows;
}
