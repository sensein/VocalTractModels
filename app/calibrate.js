/* Settings for one speaker from a short recording: silence, then productions of
 * the words or vowels of the task. The engine itself runs over the recording
 * with several prediction orders, and the order with the least spread of F1 and
 * F2 within the productions is kept. */
import { Engine, NF } from '../dsp/engine.js?v=993bd76';
export const VOICES = {
  low: { label: 'Low (most men)', order: 17, orders: [15, 17, 19], prior: [591, 1314], f0: [70, 260] },
  high: { label: 'High (most women)', order: 15, orders: [13, 15, 17], prior: [675, 1392], f0: [130, 420] },
  child: { label: 'Very high (children)', order: 13, orders: [11, 13, 15], prior: [750, 1700], f0: [170, 560] },
};
const med = a => { const b = [...a].sort((p, q) => p - q), n = b.length; return n ? b[n >> 1] : NaN; }, pct = (a, p) => { const b = [...a].sort((x, y) => x - y); return b[Math.min(b.length - 1, Math.floor(p * b.length))]; };
function run(fs, x, cfg) { const e = new Engine(fs, cfg), y = new Float32Array(128), out = []; for (let k = 0; k + 128 <= x.length; k += 128) out.push(Float64Array.from(e.process(x.subarray(k, k + 128), y))); return out; }

export function calibrate({ fs, silence, speech, voice, target = null }) {
  const V = VOICES[voice], warn = [];
  const q = run(fs, silence, { thresholdDb: 0 }).slice(20).map(f => f[1]), noise = pct(q, 0.95);
  const lev = run(fs, speech, { thresholdDb: 0 }).map(f => f[1]), top = pct(lev, 0.95);
  if (top - noise < 20) warn.push(`Speech is only ${Math.round(top - noise)} dB above the background. Move the microphone closer or find a quieter room; formant tracking gets worse below about 20 dB.`);
  let peak = 0; for (const v of speech) peak = Math.max(peak, Math.abs(v)); if (peak > 0.98) warn.push('The microphone signal reached full scale. Lower the input level.');
  const thresholdDb = Math.max(noise + 8, top - 25), prior = target ?? V.prior;
  // Pitch range first, since it sets the lifter and the delay of the pitch path.
  const f0 = run(fs, speech, { thresholdDb, f0Floor: V.f0[0], f0Ceil: V.f0[1], order: V.order, prior }).filter(f => f[3] && f[4]).map(f => f[4]);
  if (f0.length < 60) return { ok: false, warn: ['No clear voice was found. Check the microphone and try again.', ...warn], noiseDb: noise, speechDb: top };
  const m = med(f0), f0Floor = Math.max(V.f0[0] * 0.8, Math.min(m * 0.65, pct(f0, 0.05) * 0.85)), f0Ceil = Math.min(600, Math.max(m * 1.6, pct(f0, 0.95) * 1.15));
  let best = null; const tried = [];
  for (const order of V.orders) {
    const fr = run(fs, speech, { thresholdDb, f0Floor, f0Ceil, order, prior }), segs = []; let s = null;
    for (const f of fr) { if (f[3] && f[1] > top - 12) (s ??= []).push(f); else { if (s && s.length > 40) segs.push(s); s = null; } } if (s && s.length > 40) segs.push(s);
    if (!segs.length) continue;
    const spread = i => med(segs.map(g => { const v = g.slice(Math.floor(g.length * .25), Math.ceil(g.length * .75)).map(f => f[i]); return (pct(v, .84) - pct(v, .16)) / 2 / med(v); })), all = i => med(segs.flatMap(g => g.slice(Math.floor(g.length * .25), Math.ceil(g.length * .75)).map(f => f[i])));
    const o = { order, spread: spread(5) + spread(6), f1: all(5), f2: all(6), productions: segs.length }; tried.push(o); if (!best || o.spread < best.spread * 0.9) best = o;
  }
  if (!best) return { ok: false, warn: ['The productions were too short to measure formants. Hold each vowel a little longer.', ...warn], noiseDb: noise, speechDb: top };
  return { ok: true, warn, noiseDb: noise, speechDb: top, f0: m, f1: best.f1, f2: best.f2, tried, config: { order: best.order, prior: [Math.round(best.f1), Math.round(best.f2)], thresholdDb: Math.round(thresholdDb * 10) / 10, f0Floor: Math.round(f0Floor), f0Ceil: Math.round(f0Ceil) } };
}
