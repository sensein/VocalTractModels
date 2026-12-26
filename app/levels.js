/* Levels at the microphone from a short recording, for setting the gain in the
 * right order: microphone first, page level second, system volume last. */
const dB = v => 10 * Math.log10(v + 1e-12), pct = (a, p) => { const b = [...a].sort((x, y) => x - y); return b[Math.min(b.length - 1, Math.floor(p * b.length))]; };
const blocks = (x, n) => { const o = []; for (let k = 0; k + n <= x.length; k += n) { let e = 0, p = 0; for (let i = k; i < k + n; i++) { e += x[i] * x[i]; p = Math.max(p, Math.abs(x[i])); } o.push([dB(e / n), p]); } return o; };
export const HEADROOM = 2;
/* noiseDb and speechDb: medians, dB full scale, of the silent part and of the blocks with speech.
   peakDb: peaks of speech, 98th percentile over 50 ms. topGain: the page level at which these
   peaks stay 2 dB under the ceiling. gateDb: level under which the page lowers the voice path. */
export function levels(fs, silence, speech, ceilingDb) {
  const q = blocks(silence, 128).map(b => b[0]), noiseDb = pct(q, .5), top = pct(q, .98), on = blocks(speech, 128).map(b => b[0]).filter(v => v > top + 8); if (on.length * 128 / fs < .5) return { ok: false, noiseDb };
  const speechDb = pct(on, .5), pk = blocks(speech, Math.round(fs * .05)).filter(b => b[0] > top + 8).map(b => b[1]), peakDb = 20 * Math.log10(pct(pk, .98)), clipped = speech.some(v => Math.abs(v) > .98), l = { ok: true, noiseDb, speechDb, snrDb: speechDb - noiseDb, peakDb, clipped, gateDb: Math.min(top + 3, speechDb - 15), when: new Date().toISOString() };
  return { ...l, topGain: topGain(l, ceilingDb) };
}
export const topGain = (l, ceilingDb) => Math.max(-60, Math.min(20, Math.floor(ceilingDb - HEADROOM - l.peakDb)));
/* What to change at the microphone, most important first; empty if nothing. */
export function advice(l) {
  const a = []; if (!l.ok) return ['No clear speech was found. Move the microphone closer, raise the microphone level in the sound settings of the computer, and repeat.'];
  if (l.clipped) a.push('The microphone was overloaded. Lower its level in the sound settings of the computer.'); if (l.snrDb < 30) a.push('Move the microphone closer, about 5 cm from the corner of the mouth, or find a quieter room. The page raises background sound as much as the voice.'); if (l.peakDb < -30) a.push('Raise the microphone level in the sound settings of the computer.'); return a;
}
