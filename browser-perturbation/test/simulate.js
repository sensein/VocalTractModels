/* Whole path on simulated speakers: calibration, delay test, trials, export.
   node test/simulate.js DESIGN OUT.zip [gain] [rate] [blocks] [low|high] [speaker settings as JSON]   writes OUT.zip and OUT.truth.json */
import fs from 'node:fs';
import { AudioIO } from '../app/audio.js'; import { calibrate, VOICES } from '../app/calibrate.js'; import { PRESETS, trials, needsPitch } from '../app/design.js'; import { resolve } from '../app/vowels.js'; import { assemble, exportZip } from '../app/session.js';
import { fakeAudio } from './fake-audio.js'; import { Speaker } from './speaker.js';
export async function simulate(design, opt = {}, voice = 'low') {
  const sp = new Speaker({ voice, ...opt }), { S, env } = fakeAudio(sp.room), io = new AudioIO(env); await io.start({ config: { gainDb: -10, gainRampMs: 5 } });
  sp.leak = 0.3; sp.dOut += 0; const delay = await io.delayTest(-24); sp.leak = 0;        // earpiece held to the microphone
  const silence = await io.capture(2000); let left = 8; const talk = () => { if (left-- > 0) { sp.utter(100, 800); setTimeout(talk, 0); } };
  const cap = io.capture(8000); const speech = await (async () => { const step = Math.round(1.0 * 48000); let next = S.n; const id = setInterval(() => { if (S.n >= next) { sp.finish(); sp.utter(80, 820); next = S.n + step; } }, 0); const x = await cap; clearInterval(id); sp.speak = null; return x; })();
  const g = sp.gain, gp = sp.gainF0; const cal = calibrate({ fs: 48000, silence, speech, voice }); if (!cal.ok) throw new Error(cal.warn.join(' '));
  const m = await io.configure({ gainDb: -10, gainRampMs: 5, ...cal.config, pitchPath: needsPitch(design) }); const done = [], truth = []; sp.ff = 0;
  for (const d of trials(design)) {
    sp.log = []; const p = io.trial(d, -30); await new Promise(r => setImmediate(r)); sp.utter(250, d.recordMs - 500); const rec = await p; const ff = sp.ff; sp.finish();
    const t = assemble(d, 1, rec.chunks, rec.events, 48000, needsPitch(design) ? io.delayMs * 48 : 0); done.push(t); truth.push({ trial: d.index, ff, log: sp.log.map(q => [(q[0] - rec.events.trialStart) / 48000, q[1], q[2], q[3]]) });
  }
  const meta = { participant: 'sim', started: new Date().toISOString(), design, engine: io.config, processingDelayMs: io.delayMs, deviceDelay: delay, leakage: null, device: io.device, calibration: { ...cal, voice }, soundLevel: null, noiseDb: -30, page: { version: 1 } };
  await io.stop(); return { zip: Buffer.concat(await exportZip(meta, done)), truth, meta, done, speaker: sp };
}
if (process.argv[1] === new URL(import.meta.url).pathname) {
  const [, , name, out, gain, rate, blocks, voice = 'low', more = '{}'] = process.argv, d = resolve(JSON.parse(JSON.stringify(PRESETS[name])), { ih: { f1: 430, f2: 2010 }, eh: { f1: 580, f2: 1800 }, ae: { f1: 720, f2: 1690 } }); if (blocks) d.blocks = +blocks;
  const r = await simulate(d, { gain: gain ? +gain : .35, gainF0: gain ? +gain : .35, rate: rate ? +rate : 0, ...(voice === 'high' ? { f0: 210, f1: 731, f2: 2058, f3: 2979 } : {}), ...JSON.parse(more) }, voice); fs.writeFileSync(out, r.zip); fs.writeFileSync(out.replace(/\.zip$/, '.truth.json'), JSON.stringify(r.truth)); console.log(name, r.done.length, 'trials', (r.zip.length / 1e6).toFixed(0), 'MB, delay', r.meta.deviceDelay.medianMs, 'cal', JSON.stringify(r.meta.calibration.config)); process.exit(0);
}
