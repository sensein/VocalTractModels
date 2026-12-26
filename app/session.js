/* A session: settings, calibration, and trials, and their export. FORMAT.md
 * describes the files. */
import { FRAME_FIELDS, NF } from '../dsp/engine.js?v=993bd76';
import { wav, zip, tsv } from './files.js?v=993bd76';
import { limiting } from './results.js?v=993bd76';
export const FORMAT = 'browser-perturbation session', VERSION = 1;

export const TRIAL_COLUMNS = {
  trial: 'Number in the trial list, from 1', attempt: 'Attempt at this trial, from 1; a trial without a voice is repeated once',
  phase: 'test, baseline, ramp, hold, or washout', condition: 'control, a label of the design, shifted, or probe (noise in place of the voice)', prompt: 'Text shown',
  mode: 'What was heard: voice, voice+noise, noise, speech-noise, or silent',
  shift_unit: 'Unit of the formant shifts: ratio (0.25 is +25%) or mel', f1_shift: 'Requested shift of F1', f2_shift: 'Requested shift of F2', pitch_shift_cents: 'Requested pitch shift',
  whole_trial: '1 if the shift covered every voiced part of the trial', planned_onset_ms: 'Planned shift onset after voice onset; also given for control trials', planned_duration_ms: 'Planned length of the shift; n/a is to the end', ramp_ms: 'Length of the ramp at onset and offset',
  voice_onset_s: 'Voice onset, from the start of the recording', shift_onset_s: 'First shifted sample in the heard channel; for control trials, the planned time', shift_offset_s: 'End of the shift in the heard channel', voice_offset_s: 'Voice offset',
  false_starts: 'Short sounds before the voice that were not taken as the voice', duration_s: 'Length of the recording', input_peak: 'Largest microphone sample (1 is full scale)', limiter_db: 'Largest reduction by the limiter', limiter_median_db: 'Median reduction by the limiter in the analyzed voiced part', limiter_share: 'Share of that part lowered by more than 3 dB', noise_level_db: 'Level of noise in the heard signal, dB full scale; n/a is none', clock_jump_ms: 'Largest jump between the audio clock and the computer clock; above about 20 it suggests lost sound', gap_ms: 'Microphone sound missing in the recording, where the browser gave zeros', muted: '1 if the sound was muted, by a person or by the page',
  audio_file: 'Two-channel file: 1 produced, 2 heard', frames_file: 'Measurements per frame',
};
export const FRAME_HELP = { sample: 'First sample of the frame, from the start of the recording', level_db: 'Smoothed input level, dB full scale', preemph_ratio: 'Level before over level after pre-emphasis', voiced: '1 if above both thresholds',
  f0: 'Fundamental frequency, Hz; 0 is none', f1: 'Tracked F1 of the produced signal, Hz', f2: 'Tracked F2, Hz', f1_heard: 'F1 set by the filter, Hz', f2_heard: 'F2 set by the filter, Hz', cents: 'Pitch shift applied', state: '0 waiting, 1 onset not confirmed, 2 voice without shift, 3 shift, 4 shift over, 5 voice over',
  gain_db: 'Output gain', limiter_db: 'Limiter', bw1: 'Bandwidth of F1, Hz', bw2: 'Bandwidth of F2, Hz', heard_level_db: 'Level of the heard signal, dB full scale' };

/* Joins the chunks of one trial. events come from the worklet, in samples. */
export function assemble(def, attempt, chunks, events, fs, pitchDelay = 0) {
  const n = chunks.reduce((s, c) => s + c.quanta * 128, 0), produced = new Float32Array(n), heard = new Float32Array(n), frames = new Float32Array(chunks.reduce((s, c) => s + c.quanta, 0) * NF);
  let a = 0, b = 0, jump = 0, base = null, peak = 0; const t0 = chunks.length ? chunks[0].first : 0;
  for (const c of chunks) {
    produced.set(c.input.subarray(0, c.quanta * 128), a); heard.set(c.output.subarray(0, c.quanta * 128), a); a += c.quanta * 128;
    const f = c.frames.subarray(0, c.quanta * NF); for (let k = 0; k < c.quanta; k++) { for (let j = 0; j < NF; j++) frames[b + j] = f[k * NF + j]; frames[b] = f[k * NF] - t0; b += NF; }
    const d = c.clock - (c.first + c.quanta * 128) / fs * 1000; base ??= d; jump = Math.max(jump, Math.abs(d - base)); base += 0.1 * (d - base); peak = Math.max(peak, c.peak ?? 0);
  }
  const empty = chunks.reduce((s, c) => s + (c.empty ?? 0), 0), blocks = n / 128, gap = empty > .2 * blocks ? 0 : empty * 128 / fs * 1000;      // a microphone that gives exact zeros in silence is not a fault
  let lim = 0; for (let k = 12; k < frames.length; k += NF) lim = Math.min(lim, frames[k]);
  const s = v => v >= 0 ? (v - t0) / fs : null, S = def.shift, any = S.f1 || S.f2 || S.cents, late = (S.f1 || S.f2) ? pitchDelay : 0;
  const planned = events.voiceOnset >= 0 ? events.voiceOnset + S.onsetMs * fs / 1000 : -1, on = any ? events.shiftOnset : planned < events.end ? planned : -1;
  return { def, attempt, fs, produced, heard, frames, voiceOnset: s(events.voiceOnset), voiceOffset: s(events.voiceOffset), shiftOnset: on >= 0 ? s(on + late) : null, shiftOffset: any && events.shiftOffset >= 0 ? s(events.shiftOffset + late) : null,
    duration: n / fs, peak, limiterDb: lim, clockJump: jump, gapMs: gap, muted: !!events.muted, restarts: events.restarts ?? 0 };
}
const pad = n => String(n).padStart(3, '0');
export const fileBase = t => `trial-${pad(t.def.index)}${t.attempt > 1 ? `_attempt-${t.attempt}` : ''}`;
export function trialRow(t) {
  const d = t.def, S = d.shift, b = fileBase(t), L = limiting(t);
  return [d.index, t.attempt, d.phase, d.condition, d.prompt, d.mode, S.unit ?? 'ratio', S.f1, S.f2, S.cents, S.whole ? 1 : 0, S.onsetMs, S.durMs, S.rampMs, t.voiceOnset, t.shiftOnset, t.shiftOffset, t.voiceOffset, t.restarts ?? 0, t.duration, t.peak, t.limiterDb, L.median, L.share, t.noiseDb ?? null, t.clockJump, t.gapMs ?? 0, t.muted ? 1 : 0, `audio/${b}_audio.wav`, `frames/${b}_frames.tsv`];
}
export function trialFiles(t, sound = true) {
  const b = fileBase(t), rows = []; for (let k = 0; k < t.frames.length; k += NF) rows.push(Array.from(t.frames.subarray(k, k + NF), v => Math.round(v * 1000) / 1000));
  return [...(sound ? [[`audio/${b}_audio.wav`, wav([t.produced, t.heard], t.fs)]] : []), [`frames/${b}_frames.tsv`, tsv(FRAME_FIELDS, rows)]];
}
/* meta: everything about the session but the trials; see FORMAT.md. */
/* results: measures computed in the page, if there are any. sound: false leaves the recordings out. */
export function exportZip(meta, trials, { results = null, sound = true } = {}) {
  const describe = o => Object.fromEntries(Object.entries(o).map(([k, v]) => [k, { Description: v }]));
  return zip([
    ['session.json', JSON.stringify({ format: FORMAT, version: VERSION, ...meta, sound }, null, 1)], ...(results ? [['results.json', JSON.stringify(results, null, 1)]] : []),
    ['trials.tsv', tsv(Object.keys(TRIAL_COLUMNS), trials.map(trialRow))], ['trials.json', JSON.stringify(describe(TRIAL_COLUMNS), null, 1)],
    ['frames.json', JSON.stringify(describe(FRAME_HELP), null, 1)], ...trials.flatMap(t => trialFiles(t, sound))]);
}
