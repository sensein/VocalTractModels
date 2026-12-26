/* Trial designs. A design is plain data, so that it can be saved and reloaded.
 *
 * within:    control and shifted trials in random order; the shift starts at a
 *            random time after voice onset. The speaker holds the sound until
 *            followMs after that time; recordMs is the time to start speaking.
 * sustained: baseline, ramp, hold, and washout; the shift covers whole trials.
 *
 * toward:    a within design whose shifts are set from the speaker's own vowels
 *            (vowels.js), in mels along the line to a neighboring vowel.
 *
 * Shifts are ratios for F1 and F2 (0.25 is +25%) and cents for pitch. noise is
 * the level of masking noise in dB relative to the heard voice; null is none. */
export const PRESETS = {
  'F1 within trials': { name: 'F1 within trials', kind: 'within', prompts: ['eh (as in "bed"), held'], blocks: 15, control: 2, recordMs: 3000, followMs: 1000, noise: null,
    conditions: [{ label: 'up', f1: 0.25, f2: 0, cents: 0, count: 1 }, { label: 'down', f1: -0.25, f2: 0, cents: 0, count: 1 }], onsetMs: [300, 600], durMs: null, rampMs: 0, seed: 1 },
  'F1 and F2 toward neighboring vowels': { name: 'F1 and F2 toward neighboring vowels', kind: 'within', toward: 'eh', mels: 120, prompts: ['eh (as in "bed"), held'], blocks: 15, control: 2, recordMs: 3000, followMs: 1000, noise: null,
    conditions: [{ label: 'up', vowel: 'ae', f1: 0, f2: 0, cents: 0, count: 1 }, { label: 'down', vowel: 'ih', f1: 0, f2: 0, cents: 0, count: 1 }], onsetMs: [300, 600], durMs: null, rampMs: 0, seed: 1 },
  'Pitch within trials': { name: 'Pitch within trials', kind: 'within', prompts: ['ah (as in "father"), held'], blocks: 15, control: 2, recordMs: 3000, followMs: 1000, noise: null,
    conditions: [{ label: 'up', f1: 0, f2: 0, cents: 100, count: 1 }, { label: 'down', f1: 0, f2: 0, cents: -100, count: 1 }], onsetMs: [300, 600], durMs: null, rampMs: 0, seed: 1 },
  'F1 sustained': { name: 'F1 sustained', kind: 'sustained', prompts: ['bed', 'dead', 'head'], baseline: 20, ramp: 0, hold: 40, washout: 20, recordMs: 1800, noise: null,
    shift: { f1: 0.25, f2: 0, cents: 0 }, probeEvery: 0, seed: 1 },
  'F1 sustained with ramp': { name: 'F1 sustained with ramp', kind: 'sustained', prompts: ['bed', 'dead', 'head'], baseline: 20, ramp: 30, hold: 40, washout: 30, recordMs: 1800, noise: null,
    shift: { f1: 0.25, f2: 0, cents: 0 }, probeEvery: 10, seed: 1 },
};
export function random(seed) { let s = (seed >>> 0) || 1; for (let i = 0; i < 8; i++) step(); function step() { s ^= s << 13; s >>>= 0; s ^= s >>> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; } return step; }
const shuffle = (a, r) => { for (let i = a.length - 1; i > 0; i--) { const j = Math.floor(r() * (i + 1)); [a[i], a[j]] = [a[j], a[i]]; } return a; };

export function check(d) {
  const bad = [], num = (v, lo, hi, what) => { if (!Number.isFinite(v) || v < lo || v > hi) bad.push(`${what} must be between ${lo} and ${hi}.`); };
  const shift = s => { num(s.f1, -0.4, 0.5, 'F1 shift'); num(s.f2, -0.3, 0.3, 'F2 shift'); num(s.cents, -400, 400, 'Pitch shift in cents'); };
  if (!d.prompts?.length) bad.push('At least one prompt is needed.');
  num(d.recordMs, 500, 15000, 'Recording length in ms');
  if (d.noise !== null && d.noise !== undefined) num(d.noise, -40, 0, 'Masking noise in dB relative to the voice');
  if (d.kind === 'within') { num(d.followMs ?? FOLLOW, 300, 5000, 'Voice after the shift onset in ms'); num(d.blocks, 1, 200, 'Number of blocks'); num(d.control, 1, 20, 'Control trials per block'); num(d.onsetMs?.[0], 0, 10000, 'Earliest onset'); num(d.onsetMs?.[1], d.onsetMs?.[0] ?? 0, 10000, 'Latest onset'); if (d.durMs !== null) num(d.durMs, 10, 10000, 'Shift length'); if (d.toward) num(d.mels, 30, 250, 'Distance of the shift in mels'); else d.conditions.forEach(shift); if (!d.conditions.length) bad.push('At least one shifted condition is needed.'); }
  else if (d.kind === 'sustained') { for (const k of ['baseline', 'ramp', 'hold', 'washout']) num(d[k], 0, 500, k); shift(d.shift); if (!d.hold) bad.push('The hold phase needs at least one trial.'); }
  else bad.push('Unknown kind of design.');
  return bad;
}
export const FOLLOW = 1000;
/* Expected length of a trial with the pause before it, ms. */
export const trialMs = t => 1000 + (t.holdMs ? 850 + t.holdMs : t.recordMs + 200);
export const needsPitch = d => d.kind === 'within' ? d.conditions.some(c => c.cents) : !!d.shift.cents;

/* The trial list. `noiseDb` is used for probe trials with masking noise. */
export function trials(d) {
  const r = random(d.seed), out = [], P = d.prompts; let pi = 0, pool = [];
  const prompt = () => { if (!pool.length) pool = shuffle([...P], r); pi++; return pool.pop(); };
  const push = (phase, condition, shift, extra = {}) => out.push({ index: out.length + 1, phase, condition, prompt: prompt(), recordMs: d.recordMs, mode: Number.isFinite(d.noise) ? 'voice+noise' : 'voice', shift: { f1: 0, f2: 0, unit: 'ratio', cents: 0, ...shift }, ...extra });
  if (d.kind === 'within') for (let b = 0; b < d.blocks; b++) {
    const list = [...Array(d.control).fill(null), ...d.conditions.flatMap(c => Array(c.count ?? 1).fill(c))];
    for (const c of shuffle(list, r)) {
      const on = Math.round(d.onsetMs[0] + r() * (d.onsetMs[1] - d.onsetMs[0]));        // control trials get an onset too, for alignment
      push('test', c ? c.label : 'control', { f1: c?.f1 ?? 0, f2: c?.f2 ?? 0, cents: c?.cents ?? 0, unit: d.conditions[0].unit ?? 'ratio', whole: false, onsetMs: on, durMs: d.durMs, rampMs: d.rampMs ?? 0 }, { holdMs: on + (d.followMs ?? FOLLOW) });
    }
  } else {
    const at = k => ({ f1: d.shift.f1 * k, f2: d.shift.f2 * k, cents: d.shift.cents * k, whole: true, onsetMs: 0, durMs: null, rampMs: 0 });
    let since = 0; const add = (phase, k) => { push(phase, k ? 'shifted' : 'control', at(k)); if (d.probeEvery && ++since % d.probeEvery === 0) push(phase, 'probe', at(0), { mode: 'noise' }); };
    for (let i = 0; i < d.baseline; i++) add('baseline', 0);
    for (let i = 0; i < d.ramp; i++) add('ramp', (i + 1) / (d.ramp + 1));
    for (let i = 0; i < d.hold; i++) add('hold', 1);
    for (let i = 0; i < d.washout; i++) add('washout', 0);
  }
  return out;
}
/* What the engine receives (JSON has no infinity, so null stands for "to the end"). */
export const engineTrial = (t, noiseDb) => ({ ...t.shift, durMs: t.shift.durMs ?? Infinity, mode: t.mode, noiseDb });
