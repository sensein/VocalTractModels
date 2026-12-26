/* Shifts of F1 and F2 toward the neighboring vowels of the speaker, after
 * Niziolek and Guenther (2013): the same distance in mels toward each neighbor,
 * along the line from the speaker's own vowel to it. */
import { NF } from '../dsp/engine.js?v=993bd76';
import { track, median } from './results.js?v=993bd76';
export const mel = f => 1127.01048 * Math.log(1 + f / 700), hz = m => (Math.exp(m / 1127.01048) - 1) * 700;
export const VOWELS = { ih: { word: 'bid', symbol: 'ɪ' }, eh: { word: 'bed', symbol: 'ɛ' }, ae: { word: 'bad', symbol: 'æ' } };
/* Averages for men from Peterson and Barney (1952), used only to show a design before the speaker's own vowels are known. */
const TYPICAL = { ih: { f1: 390, f2: 1990 }, eh: { f1: 530, f2: 1840 }, ae: { f1: 660, f2: 1720 } };
export function resolve(d, vowels) {
  if (!d.toward) return d; const V = vowels ?? TYPICAL, a = V[d.toward];
  return { ...d, vowels: vowels ?? null, conditions: d.conditions.map(c => { const b = V[c.vowel], x = mel(b.f1) - mel(a.f1), y = mel(b.f2) - mel(a.f2), D = Math.hypot(x, y); return { ...c, unit: 'mel', f1: Math.round(x / D * d.mels * 10) / 10, f2: Math.round(y / D * d.mels * 10) / 10, distance: Math.round(D) }; }) };
}
/* F1 and F2 of one held vowel, medians of its middle half. frames: rows of the engine. */
export function measureVowel(fs, produced, frames) {
  const on = []; for (let k = 0; k < frames.length; k += NF) if (frames[k + 3]) on.push(frames[k] / fs); if (on.length * 128 / fs < .25) return null;
  const a = on[0], b = on.at(-1), t = { produced, frames, fs, duration: produced.length / fs }, { g, y, y2 } = track(t, 'both', a + .25 * (b - a), a + .75 * (b - a), 2), f1 = median(y), f2 = median(y2); return Number.isFinite(f1) && Number.isFinite(f2) ? { f1, f2 } : null;
}
/* Tokens of each vowel to medians, with what is wrong with them. */
export function summarize(tokens) {
  const V = {}, warn = []; for (const [k, l] of Object.entries(tokens)) { const q = l.filter(Boolean); if (q.length < 3) { warn.push(`Too few clear recordings of "${VOWELS[k].word}".`); continue; } const f1 = median(q.map(t => t.f1)), f2 = median(q.map(t => t.f2)); V[k] = { f1: Math.round(f1), f2: Math.round(f2), n: q.length, spreadMel: Math.round(median(q.map(t => Math.hypot(mel(t.f1) - mel(f1), mel(t.f2) - mel(f2))))) }; if (V[k].spreadMel > 60) warn.push(`The recordings of "${VOWELS[k].word}" differ much from each other.`); }
  if (V.ih && V.eh && V.ae) for (const k of ['ih', 'ae']) if (Math.hypot(mel(V[k].f1) - mel(V.eh.f1), mel(V[k].f2) - mel(V.eh.f2)) < 50) warn.push(`"${VOWELS[k].word}" and "bed" are less than 50 mels apart, so the direction between them is uncertain.`);
  return { ok: !!(V.ih && V.eh && V.ae), vowels: V, warn };
}
