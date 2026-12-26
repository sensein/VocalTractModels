import { AudioIO, findShortest } from './audio.js?v=993bd76';
import { VOICES, calibrate } from './calibrate.js?v=993bd76';
import { PRESETS, trials as makeTrials, check, needsPitch, trialMs } from './design.js?v=993bd76';
import { VOWELS, resolve, measureVowel, summarize, mel } from './vowels.js?v=993bd76';
import { levels, topGain, advice } from './levels.js?v=993bd76';
import { assemble, exportZip } from './session.js?v=993bd76';
import { Meter } from './meter.js?v=993bd76';
import { analyze, summary as tally, trialLevel, chart, quality, limiting, EXCLUDE, CHECK } from './results.js?v=993bd76';
import * as store from './store.js?v=993bd76';
import { NF } from '../dsp/engine.js?v=993bd76';

const $ = id => document.getElementById(id), clone = o => JSON.parse(JSON.stringify(o)), sleep = ms => new Promise(r => setTimeout(r, ms)), QUIET = -30;
const S = { io: new AudioIO(), gain: QUIET, levelSet: false, muted: false, voice: 'low', cfg: { order: 17, prior: [591, 1314], thresholdDb: -45, f0Floor: 70, f0Ceil: 260, lookaheadMs: 0, winMs: 20, liftMs: -0.65, analysisHz: 16000, levelMatch: true },
  design: clone(PRESETS['F1 within trials']), cal: null, delay: null, leak: null, levels: null, vowels: null, search: null, spl: null, session: null, running: false, busy: false, frames: [], noiseDb: -40, listening: false, hearing: false };
globalThis.bp = S;                                          // for inspection in the console

const minutes = n => `${n} ${n === 1 ? 'minute' : 'minutes'}`;
const say = (t, warn = true) => { const m = $('msg'); m.hidden = !t; m.textContent = t ?? ''; m.classList.toggle('info', !!t && !warn); };
const guard = f => async (...a) => { say(''); try { await f(...a); } catch (e) { say(e.message || String(e)); } };
const live = () => !!S.io.node, meter = new Meter([...document.querySelectorAll('[data-meter]')]), el = (tag, text, cls) => { const e = document.createElement(tag); if (text !== undefined) e.textContent = text; if (cls) e.className = cls; return e; };
const row = (cells, head = true) => { const r = el('tr'); cells.forEach((c, i) => { const d = el(i || !head ? 'td' : 'th', c); if (!i && head) d.scope = 'row'; r.append(d); }); return r; }, sign = v => `${v < 0 ? '−' : '+'}${Math.abs(v).toFixed(0)}`, clock = t => new Date(t).toLocaleTimeString([], { hour: 'numeric', minute: '2-digit' });
/* Fills a progress bar over ms. */
const bar = (id, ms, from = 0) => { const i = $(id).firstElementChild, t0 = performance.now() - from, k = setInterval(() => { i.style.width = `${Math.min(100, (performance.now() - t0) / ms * 100)}%`; }, 50); return () => { clearInterval(k); i.style.width = '0'; }; };

// ---------------------------------------------------------------- steps
function show(step) {
  for (const b of $('steps').children) b.setAttribute('aria-current', b.dataset.step === step);
  for (const s of document.querySelectorAll('main > section')) s.hidden = s.id !== step;
  if (step !== 'listen') stopListening(); if (step !== 'setup') hear(false); if (step === 'data') sessions(); if (step === 'run') readiness(); if (step === 'design') drawDesign(); if (step === 'voice') { drawConfig(); drawVowels(); }
}
$('steps').onclick = e => { if (e.target.dataset.step && !S.busy) { say(''); show(e.target.dataset.step); } };

// ---------------------------------------------------------------- setup
async function devices() {
  try { const { inputs, outputs } = await AudioIO.devices(S.io.env); for (const [id, l] of [['input', inputs], ['output', outputs]]) { const was = $(id).value; $(id).replaceChildren(new Option('Default', ''), ...l.filter(d => d.deviceId && d.deviceId !== 'default').map(d => new Option(d.label || 'Unnamed device', d.deviceId))); $(id).value = was; if ($(id).selectedIndex < 0) $(id).value = ''; } $('output').closest('label').hidden = !('setSinkId' in (globalThis.AudioContext?.prototype ?? {})); } catch { /* names appear after permission */ }
}
/* The design with its shifts set from the vowels of the speaker, where it needs them. */
const active = () => resolve(S.design, S.vowels?.vowels);
const engineConfig = () => ({ ...S.cfg, holdMs: S.design.kind === 'within' ? 50 : 20, gateDb: $('gaps').checked && S.levels ? S.levels.gateDb : null, gainDb: S.gain, ceilingDb: ceiling(), pitchPath: needsPitch(S.design) }), devicesNow = () => ({ inputId: $('input').value, outputId: $('output').value });
const ceiling = () => S.spl ? Math.min(-6, S.spl.max - S.spl.offset + 3) : -12;       // peak of a sine at the largest level allowed
$('phones').onchange = () => { audioState(); };
async function startAudio() {
  S.busy = true; $('start').disabled = true; try { S.gain = QUIET; S.levelSet = false; if (S.muted) mute(false); gain(); await S.io.start({ ...devicesNow(), config: engineConfig() }); S.delay = S.leak = S.search = null; await devices(); } finally { S.busy = false; audioState(); drawTests(); }
}
$('start').onclick = guard(async () => { if (live()) { hear(false); stopListening(); await S.io.stop(); audioState(); return; } await startAudio(); if (S.io.warnings.length) say(S.io.warnings.join('\n')); });
$('input').onchange = $('output').onchange = guard(async () => { if (!live() || S.busy) return; hear(false); await startAudio(); say(['Device changed. Measure delay and gain again, and set the level again.', ...S.io.warnings].join('\n')); });
S.io.onerror = m => { S.hearing = S.listening = false; $('hearon').textContent = 'Start listening'; if (S.running) { S.session.stopped = true; S.next?.(); S.next = null; } S.io.stop().then(() => { audioState(); say(m); }); };
const ON = ['recvow', 'check', 'delay', 'short', 'leak', 'up', 'down', 'hearme', 'calnoise', 'cal', 'hearon', 'panic', 'apply'];
function audioState() {
  const on = live(), idle = on && !S.busy; $('start').textContent = on ? 'Stop audio' : 'Start audio'; $('start').disabled = S.busy || !(on || $('phones').checked); $('why').hidden = on || $('phones').checked; for (const id of ON) $(id).disabled = id === 'panic' ? !on : !idle; for (const e of document.querySelectorAll('.needs')) e.hidden = on;
  $('hearme').textContent = S.hearing ? 'Stop' : 'Hear my voice'; $('devinfo').hidden = !on; readiness(); if (!on) { $('line').textContent = 'Audio is off'; meter.off(); return; }
  const d = S.io.device; if (d) $('devinfo').textContent = `Microphone: ${d.input || 'unnamed'}\nHeadphones: ${d.output}\nSampling rate: ${d.sampleRate} Hz\nAutomatic gain control: ${S.io.agc === 'off' ? 'off, as the browser reports' : S.io.agc}\nEcho cancellation and noise suppression: ${['echoCancellation', 'noiseSuppression', 'voiceIsolation'].some(k => d.inputSettings[k]) ? 'on' : 'off'}`;
}
/* Mute stops every sound of the page. During a session it also pauses it, and the trial is repeated. */
function mute(on, why = 'Muted. Press Unmute to restore the sound.') {
  S.muted = on; if (live()) { if (!on) S.io.reset(); S.io.mute(on); } $('panic').textContent = on ? 'Unmute' : 'Mute (Esc)'; if (!on) { say(''); readiness(); return; }
  hear(false); if (S.running) { if (!S.session.stopped) { S.session.paused = true; why = why.startsWith('Muted.') ? 'Muted. The session is paused. Press Continue to restore the sound at the same level.' : why; } if (S.io.wait) { S.cut = true; S.io.cancel(); } } say(why); readiness();
}
$('panic').onclick = guard(async () => { mute(!S.muted); });
S.io.ontrip = () => { S.gain = QUIET; S.levelSet = false; gain(); if (S.running) S.session.stopped = true; mute(true, `The page muted itself because the output stayed at its limit, as when headphones feed back into the microphone. ${S.running ? 'The session has ended, and its recordings are kept. ' : ''}Check the headphones, press Unmute, and raise the level again from the start.`); S.next?.(); S.next = null; };
/* Speech peaks reach the ceiling at this level. Above it, the page limits the sound and it gets no louder. */
const highest = () => S.levels ? topGain(S.levels, ceiling()) : -10;
function drawTop(at) {
  $('limited').textContent = !live() ? '' : S.gain > highest() && S.levels ? `The level is above the highest useful level for this voice, ${highest()} dB. The page limits the sound there, so it gets no louder. Lower the level, and raise the system volume instead.` : !at && S.gain < highest() ? '' : S.levels ? `This is the highest useful level for this voice (${highest()} dB). Above it the page would limit the sound, and it would get no louder. For a louder voice, raise the system volume in small steps.` : 'To raise the level further, press Check my voice first.';
}
function setLevels(l) { S.levels = l.ok ? l : null; if (l.ok) S.io.configure(engineConfig()); drawTop(); }
$('gaps').onchange = () => { if (live()) S.io.configure(engineConfig()); };
$('check').onclick = guard(async () => {
  if (S.busy) return; hear(false); stopListening(); S.busy = true; audioState(); const p = $('checkprompt'), out = $('checkout'); let stop; out.textContent = '';
  try {
    S.io.monitor(null); p.textContent = 'Stay silent'; await sleep(400); stop = bar('checkbar', 1500); const quiet = await S.io.capture(1500); stop(); p.textContent = `Now speak. ${words()}`; stop = bar('checkbar', 5000); const x = await S.io.capture(5000); stop();
    const l = levels(S.io.ctx.sampleRate, quiet, x, ceiling()), a = advice(l); setLevels(l); out.textContent = `${l.ok ? `Speech ${l.speechDb.toFixed(0)} dB, background ${l.noiseDb.toFixed(0)} dB full scale, ${l.snrDb.toFixed(0)} dB apart. Highest useful level of the page: ${l.topGain} dB.\n` : ''}${a.length ? a.join('\n') : 'Suitable.'}${a.length && l.ok ? '\nThen check again.' : ''}`;
  } finally { stop?.(); p.textContent = ''; S.busy = false; audioState(); }
});
function gain() {
  drawTop();
  $('gain').textContent = `${S.gain} dB`; if (live()) S.io.setGain(S.gain); const G = S.delay?.gainDb; if (S.delay?.loop !== 'ear' || !Number.isFinite(G)) { $('heardout').textContent = ''; return; }
  const d = S.gain + G; $('heardout').textContent = `At this level, your voice at the earpiece is about ${Math.abs(d).toFixed(0)} dB ${d < 0 ? 'softer' : 'louder'} than at the microphone.`;
}
/* Steps of 4 dB while the voice at the earpiece is still far softer than at the microphone, else 2 dB. */
const step = d => () => { if (d > 0 && S.gain >= highest()) { drawTop(true); return; } S.gain = Math.max(-60, Math.min(Math.max(highest(), S.gain + Math.min(0, d)), S.gain + d * (S.gain + (S.delay?.gainDb ?? NaN) < (d > 0 ? -12 : -8) ? 2 : 1))); S.levelSet = true; gain(); hear(true); if ($('tests').tBodies[0].rows.length) drawTests(); readiness(); };
$('up').onclick = step(2); $('down').onclick = step(-2);
function hear(on) { if (on === S.hearing || (on && (S.busy || !live()))) return; S.hearing = on; if (live()) S.io.monitor(on ? { mode: 'voice' } : null); $('hearme').textContent = on ? 'Stop' : 'Hear my voice'; }
$('hearme').onclick = guard(async () => { if (!S.hearing) S.levelSet = true; hear(!S.hearing); readiness(); });
async function sweeps(f, text) {
  if (S.muted) throw new Error('The sound is muted. Press Unmute first.'); hear(false); stopListening(); S.busy = true; audioState(); try { $('delayout').textContent = text; return await f(); } finally { S.busy = false; audioState(); }
}
/* Part of the measured round trip: sound comes and goes in blocks. The window is used only to measure formants, and the sound does not wait for it. */
const inside = () => { const fs = S.io.ctx?.sampleRate ?? 48000; return [row(['Block of the page, contained in the round trip', `128 samples, ${(128 / fs * 1000).toFixed(1)} ms`]), row(['Analysis window for formants, not a delay of the sound', `${S.cfg.winMs} ms; the shift follows a moving formant 13 to 17 ms late`])]; };
const NOTFOUND = r => `The sweeps were not found in the microphone signal${r ? ` (match ${r.match.toFixed(2)})` : ''}. Move the earpiece onto the microphone or raise the system volume, and repeat.`;
async function full() { const r = await S.io.delayTest(-24); if (r.ok) Object.assign(S.io.device, await S.io.latencies()); return r; }
function keepDelay(r) {
  if (!r.ok) { S.delay = null; $('delayout').textContent = NOTFOUND(r); } else {
    const was = S.delay, loop = $('loop').value; S.delay = { ...r, loop, gainDb: loop === 'ear' ? r.gainDb : null, before: was?.loop === loop ? { gainDb: was.gainDb, medianMs: was.medianMs, when: was.when } : null };
    $('delayout').textContent = r.peak > .98 ? 'Done, but the microphone was overloaded by the sweeps, so the gain is not valid. Lower the microphone level or the system volume, and repeat.' : 'Done.'; if (r.peak > .98) S.delay.gainDb = null;
  } gain(); drawTests(); readiness();
}
$('delay').onclick = guard(async () => { keepDelay(await sweeps(full, 'Playing sweeps, 6 s')); });
$('short').onclick = guard(async () => {
  const start = S.delay?.medianMs; let r; const shown = await sweeps(async () => { r = S.search = await findShortest(S.io, { ...devicesNow(), config: engineConfig() }, { onstep: (q, log) => { $('delayout').textContent = `Searching, connection ${log.length}: ${q.ms === null ? 'sweeps not found' : `${q.ms.toFixed(1)} ms`}`; S.search = { log }; drawTries(); } }); S.io.setGain(S.gain); return r.ok ? full() : null; }, 'Searching');
  drawTries(); if (!shown) { $('delayout').textContent = NOTFOUND(); return; } keepDelay(shown); if (!shown.ok) return; const a = start ?? r.beforeMs, b = shown.medianMs;
  $('delayout').textContent = a - b > 1 ? `The round trip is now ${b.toFixed(1)} ms, before ${a.toFixed(1)} ms. It holds until audio stops or a device changes.` : `The round trip stays at ${b.toFixed(1)} ms with this browser and these devices. See below for other ways to shorten it.`; if (a - b <= 1) $('where').open = true;
});
export const verdict = ms => ms <= 20 ? 'Short; laboratory systems give 11 to 39 ms' : ms <= 25 ? 'Within the range of laboratory systems (11 to 39 ms)' : ms <= 40 ? 'Upper end of laboratory systems (11 to 39 ms)' : ms < 75 ? 'Longer than laboratory systems (11 to 39 ms); adaptation may be reduced, and speech is disturbed from about 50 ms' : 'Too long; adaptation to shifted formants fell by about half at 75 ms in one study';
$('leak').onclick = guard(async () => {
  const r = await sweeps(() => S.io.delayTest(-34), 'Playing sweeps, 6 s'); S.leak = { found: r.ok, returnDb: r.ok ? r.gainDb : null, match: r.match, when: r.when }; $('delayout').textContent = 'Done.'; drawTests(); readiness();
});
function drawTests() {
  const b = $('tests').tBodies[0], l = [], d = S.delay, ms = v => `${v.toFixed(1)} ms`; if (d) {
    const p = 500 / S.cfg.f0Floor + .3, was = d.before, pitch = needsPitch(S.design);
    l.push(['Round trip of the device', `${ms(d.medianMs)} (${d.minMs.toFixed(1)} to ${d.maxMs.toFixed(1)}, ${d.used} of ${d.count} sweeps)`, `Measured ${clock(d.when)}`], [`Mouth to ear, formant shifts${pitch ? '' : ' (this design)'}`, ms(d.medianMs), verdict(d.medianMs)], [`Mouth to ear, pitch shifts${pitch ? ' (this design)' : ''}`, ms(d.medianMs + p), `${verdict(d.medianMs + p)}. The page adds ${ms(p)}, half the longest pitch period`]);
    if (Number.isFinite(d.gainDb)) { const c = was && Number.isFinite(was.gainDb) ? d.gainDb - was.gainDb : null; l.push(['Gain, headphones to microphone', `${sign(d.gainDb)} dB`, c === null ? `Measured ${clock(d.when)}` : Math.abs(c) > 2 ? `Changed by ${sign(c)} dB since ${clock(was.when)}: check the volume and the position of the earpiece` : `Within 2 dB of the test at ${clock(was.when)}`], ['Page level for equal level at earpiece and microphone', `${sign(-d.gainDb)} dB`, `Now at ${S.gain} dB, ${Math.abs(S.gain + d.gainDb).toFixed(0)} dB ${S.gain + d.gainDb < 0 ? 'lower' : 'higher'}`]); }
    if (Number.isFinite(d.driftDb)) l.push(['Change of the gain during the test', `${d.driftDb < 0 ? '−' : '+'}${Math.abs(d.driftDb).toFixed(1)} dB`, Math.abs(d.driftDb) < 1 ? 'Constant: no sign of automatic gain control' : 'Not constant: the earpiece moved, or the computer or the microphone changes its gain by itself. Switch such a setting off, and repeat']);
    if (d.loop === 'cable') l.push(['Gain, headphones to microphone', 'Not measured', 'A cable leaves out the headphones and the microphone']);
  }
  if (S.leak) l.push(['Leakage while worn', S.leak.found ? `${sign(S.leak.returnDb)} dB` : 'None found', S.leak.found ? 'Use closed headphones, or place the microphone farther from them' : 'Suitable']);
  b.replaceChildren(...l.map(r => row(r))); $('tests').hidden = !l.length; const v = S.io.device, q = $('parts').tBodies[0]; if (!v || !live()) { q.replaceChildren(...inside()); return; }
  const n = x => Number.isFinite(x) ? ms(x) : 'not reported', input = Number.isFinite(v.inputLatencyMs) ? v.inputLatencyMs : v.inputBufferMs, rest = (d?.medianMs ?? NaN) - [v.baseLatencyMs, v.outputLatencyMs, input].filter(Number.isFinite).reduce((a, x) => a + x, 0);
  q.replaceChildren(row(['Output buffer of the browser', n(v.baseLatencyMs)]), row(['Output of the system and device, as reported', n(v.outputLatencyMs)]), row([Number.isFinite(v.inputLatencyMs) ? 'Microphone input, as reported' : 'Microphone buffer, as reported', n(input)]), row(['Not reported: microphone queue, converters, drivers', rest > 0 ? ms(rest) : d ? 'none' : 'measure the delay first']), ...inside());
}
function drawTries() { const l = S.search?.log ?? []; $('tries').hidden = !l.length; $('tries').tBodies[0].replaceChildren(...l.map((r, i) => row([`${i + 1}, ${r.setting}`, `${r.rate} Hz`, r.ms === null ? 'not found' : `${r.ms.toFixed(1)} ms`, r.gapMs === null ? 'not known' : r.gapMs > 0 ? `${r.gapMs.toFixed(0)} ms` : 'none']))); }
$('calnoise').onclick = guard(async () => { await sweeps(async () => { await S.io.configure({ ...engineConfig(), ceilingDb: -12 }); S.io.monitor({ mode: 'noise', noiseDb: -40 }); await sleep(6000); S.io.monitor(null); await S.io.configure(engineConfig()); }, 'Playing noise, 6 s'); $('delayout').textContent = ''; });
$('spl').onchange = $('splmax').onchange = guard(async () => {
  const v = parseFloat($('spl').value), max = Math.min(90, parseFloat($('splmax').value) || 85); if (!Number.isFinite(v)) { S.spl = null; $('splout').textContent = ''; } else { S.spl = { reading: v, noiseDb: -40, offset: v + 40, max, weighting: 'A' }; $('splout').textContent = `0 dB full scale corresponds to ${(v + 40).toFixed(1)} dB(A) for this noise. Output is limited to about ${max} dB(A).`; }
  if (live()) await S.io.configure(engineConfig());
});

// ---------------------------------------------------------------- voice
$('kind').replaceChildren(...Object.entries(VOICES).map(([k, v]) => new Option(v.label, k)));
$('kind').onchange = () => { S.voice = $('kind').value; const v = VOICES[S.voice]; Object.assign(S.cfg, { order: v.order, prior: [...v.prior], f0Floor: v.f0[0], f0Ceil: v.f0[1] }); forget(); };
/* The settings belong to one speaker and one kind of voice. */
function forget() { S.cal = null; S.vowels = null; drawVowels(); $('calout').textContent = ''; meter.reference(null); drawConfig(); readiness(); if (live()) S.io.configure(engineConfig()); }
$('who').onchange = () => { if (S.levels) { S.levels = null; $('checkout').textContent = ''; drawTop(); } if (S.cal) { $('kind').onchange(); say('The participant changed, so the voice settings were cleared.', false); } readiness(); };
const CFG = [['order', 'Prediction order', 1], ['prior0', 'F1 prior, Hz', 1], ['prior1', 'F2 prior, Hz', 1], ['thresholdDb', 'Level threshold, dB full scale', .5], ['f0Floor', 'Lowest pitch, Hz', 1], ['f0Ceil', 'Highest pitch, Hz', 1], ['lookaheadMs', 'Look-ahead for moving formants, ms', 1], ['winMs', 'Analysis window, ms', 1], ['analysisHz', 'Analysis rate, Hz (16000 or 12000)', 4000]];
const LIM = { order: [8, 20], prior0: [150, 1200], prior1: [500, 3500], thresholdDb: [-90, -5], f0Floor: [50, 400], f0Ceil: [100, 700], lookaheadMs: [0, 20], winMs: [10, 40], analysisHz: [12000, 16000] };
const getC = k => k.startsWith('prior') ? S.cfg.prior[+k[5]] : S.cfg[k];
function drawConfig() { $('cfg').replaceChildren(...CFG.map(([k, t, step]) => { const l = document.createElement('label'), i = document.createElement('input'); i.type = 'number'; i.step = step; i.value = getC(k); i.dataset.k = k; l.append(t, i); return l; })); if (!S.busy) $('calprompt').textContent = words(); }
$('apply').onclick = guard(async () => {
  const c = clone(S.cfg); for (const i of $('cfg').querySelectorAll('input')) { const k = i.dataset.k, v = parseFloat(i.value), [a, b] = LIM[k]; if (!(v >= a && v <= b)) throw new Error(`${i.parentNode.firstChild.textContent} must be between ${a} and ${b}.`); if (k.startsWith('prior')) c.prior[+k[5]] = v; else c[k] = v; }
  if (c.f0Ceil < c.f0Floor * 1.3) throw new Error('The highest pitch must be well above the lowest.'); S.cfg = c; await S.io.configure(engineConfig()); say('These values are in use.', false);
});
/* The speaker's own vowels, for shifts toward the neighbors. */
function drawVowels() {
  const box = $('vowels'), V = S.vowels; box.hidden = !S.design.toward; const t = $('vowtable'), D = active(); t.hidden = !V?.ok; if (!V) { $('vowout').textContent = ''; return; } if (!V.ok) { $('vowout').textContent = `Repeat: ${V.warn.join(' ')}`; return; }
  t.tBodies[0].replaceChildren(...['ih', 'eh', 'ae'].map(k => { const c = D.conditions?.find(c => c.vowel === k), v = V.vowels[k]; return row([`${k} (${VOWELS[k].word})`, `${v.f1} Hz`, `${v.f2} Hz`, c?.distance ? `${c.distance} mels` : '', c?.distance ? `F1 ${sign(c.f1)}, F2 ${sign(c.f2)} mels: ${Math.round(D.mels / c.distance * 100)}% of the way` : '']); }));
  const far = D.conditions.filter(c => c.distance && D.mels > 1.2 * c.distance); $('vowout').textContent = [V.warn.length ? `Repeat: ${V.warn.join(' ')}` : 'Suitable.', far.length ? `The shift goes beyond the vowel in ${far.map(c => `"${VOWELS[c.vowel].word}"`).join(' and ')}. A smaller distance can be set in Design.` : ''].filter(Boolean).join('\n');
}
$('recvow').onclick = guard(async () => {
  if (S.busy) return; if (S.muted) throw new Error('The sound is muted. Press Unmute first.'); if (!S.cal?.ok) throw new Error('Record the settings for this speaker first (above).'); hear(false); stopListening(); S.busy = true; audioState(); const p = $('vowprompt'), h = $('vowhint'), tok = { ih: [], eh: [], ae: [] }; let stop = () => {}; $('vowout').textContent = '';
  try {
    S.io.monitor(null); await S.io.configure({ ...engineConfig(), holdMs: 50 }); const list = [0, 1, 2, 3].flatMap(() => ['ih', 'eh', 'ae'].sort(() => Math.random() - .5)); let n = 0;
    for (const k of list) {
      p.textContent = ''; await sleep(500); if (!await silence('vowhint')) throw new Error('The recording of the vowels was stopped.'); p.textContent = `${k} (as in "${VOWELS[k].word}")`; h.textContent = `${++n} of ${list.length}. Hold it until the bar is full.`; S.io.onvoice = m => { stop(); stop = m.on ? bar('vowbar', m.holdMs, m.sinceMs) : () => {}; };
      const def = { index: n, phase: 'vowel', condition: k, recordMs: 3000, holdMs: 900, mode: 'silent', shift: { f1: 0, f2: 0, cents: 0, unit: 'ratio', whole: false, onsetMs: 600, durMs: null, rampMs: 0 } }, r = await S.io.trial(def, -90), t = assemble(def, 1, r.chunks, r.events, S.io.ctx.sampleRate); stop(); if (S.muted) throw new Error('Muted. Record the vowels again.'); tok[k].push(t.voiceOnset === null ? null : measureVowel(t.fs, t.produced, t.frames));
    }
    S.vowels = { ...summarize(tok), when: new Date().toISOString() };
  } finally { stop(); S.io.onvoice = null; S.busy = false; p.textContent = h.textContent = ''; if (live()) S.io.configure(engineConfig()); audioState(); drawVowels(); drawDesign(); }
});
const words = () => `Say several times, holding each vowel for about a second: ${S.design.prompts.map(p => p.replace(/,?\s*held$/, '')).join(', ')}`;
$('cal').onclick = guard(async () => {
  if (S.busy) return; if (S.muted) throw new Error('The sound is muted. Press Unmute first.'); hear(false); S.busy = true; audioState(); $('calout').textContent = ''; const p = $('calprompt'); let stop;
  try {
    S.io.monitor(null); p.textContent = 'Stay silent (2 s)'; await sleep(400); stop = bar('calbar', 2000); const silence = await S.io.capture(2000); stop(); p.textContent = `Now speak (8 s). ${words()}`; stop = bar('calbar', 8000); const speech = await S.io.capture(8000); stop();
    p.textContent = 'Computing'; await sleep(30); const r = calibrate({ fs: S.io.ctx.sampleRate, silence, speech, voice: S.voice }); S.cal = { ...r, voice: S.voice, when: new Date().toISOString() }; const l = levels(S.io.ctx.sampleRate, silence, speech, ceiling()); if (l.ok) S.levels = l;
    if (r.ok) { Object.assign(S.cfg, r.config); S.noiseDb = Math.max(-60, Math.min(-20, Math.round(r.speechDb + S.gain))); await S.io.configure(engineConfig()); meter.reference(r.speechDb, r.noiseDb); drawConfig(); $('calout').textContent = `${r.warn.length ? `Repeat: ${r.warn.join(' ')}` : 'Suitable.'}\nPitch ${r.f0.toFixed(0)} Hz, F1 ${r.f1.toFixed(0)} Hz, F2 ${r.f2.toFixed(0)} Hz (medians). Prediction order ${r.config.order}.\nSpeech ${r.speechDb.toFixed(0)} dB, background ${r.noiseDb.toFixed(0)} dB, threshold ${r.config.thresholdDb.toFixed(0)} dB full scale.`; } else $('calout').textContent = `Repeat: ${r.warn.join(' ')}`;
  } finally { stop?.(); S.busy = false; if (live()) p.textContent = words(); audioState(); drawTests(); }
});

// ---------------------------------------------------------------- listen
const shiftNow = () => ({ f1: $('s1').value / 100, f2: $('s2').value / 100, cents: +$('s3').value, unit: 'ratio', whole: true, mode: $('hear').value, noiseDb: S.noiseDb });
function sliders() { const s = shiftNow(), g = v => `${v > 0 ? '+' : ''}${v}`; $('o1').textContent = `${g($('s1').value)}%`; $('o2').textContent = `${g($('s2').value)}%`; $('o3').textContent = `${g($('s3').value)} cents`; for (const k of ['1', '2', '3']) $('s' + k).setAttribute('aria-valuetext', $('o' + k).textContent); if (S.listening) S.io.monitor(s); }
for (const id of ['s1', 's2', 's3', 'hear']) $(id).oninput = sliders;
$('zero').onclick = () => { $('s1').value = $('s2').value = $('s3').value = 0; sliders(); };
$('hearon').onclick = guard(async () => { if (S.listening) return stopListening(); if (S.muted) throw new Error('The sound is muted. Press Unmute first.'); if (!S.levelSet) throw new Error('Set the sound level first (Setup).'); S.listening = true; $('hearon').textContent = 'Stop listening'; S.frames = []; await S.io.configure({ ...engineConfig(), pitchPath: true }); S.io.monitor(shiftNow()); draw(); });
function stopListening() { if (!S.listening) return; S.listening = false; $('hearon').textContent = 'Start listening'; if (live()) { S.io.monitor(null); S.io.configure(engineConfig()); } }
let lastLine = 0;
S.io.onframe = (f, m) => {
  if (S.listening) { S.frames.push(Float32Array.from(f)); if (S.frames.length > 120) S.frames.shift(); }
  for (let k = 3; k < m.quanta * NF; k += NF) if (m.frames[k]) S.voicedAt = m.first + (k - 3) / NF * 128; S.clock = m.first + m.quanta * 128;
  if (S.hearing && f[3]) { S.lim = (S.lim ?? 0) * .95 + (f[12] < -3 ? .05 : 0); if (S.lim > .5 && S.gain <= highest()) $('limited').textContent = 'The page is limiting the sound, so raising the level adds no loudness. Lower the level, or raise the system volume instead.'; }
  const now = performance.now(); if (now - lastLine > 200) { lastLine = now; $('line').textContent = S.muted ? 'Muted' : f[1] === 0 && f[2] === 0 ? 'Test sweeps' : f[11] === undefined ? '' : `Output ${f[15] < -90 ? 'silent' : `${f[15].toFixed(0)} dB`}${f[12] < -1 ? ', limited' : ''}`; }
  if (f[1] !== 0 || f[2] !== 0) meter.push(f[1], m.peak, f[3] > 0, now);                    // both are zero during sweeps
};
function draw() {
  if (!S.listening) return; requestAnimationFrame(draw); const c = $('plot'), g = c.getContext?.('2d'); if (!g) return;
  const r = devicePixelRatio || 1, w = c.clientWidth, h = 320; if (c.width !== Math.round(w * r)) { c.width = Math.round(w * r); c.height = h * r; } g.setTransform(r, 0, 0, r, 0, 0); g.clearRect(0, 0, w, h);
  const css = getComputedStyle(document.documentElement), col = k => { g.fillStyle = css.getPropertyValue(k); }, top = 3600, y = v => h - v / top * h, dark = matchMedia('(prefers-color-scheme: dark)').matches, pick = (a, b) => dark ? b : a;
  g.font = '13px system-ui'; g.fillStyle = pick('#5a626c', '#a2abb6'); for (const v of [500, 1000, 1500, 2000, 2500, 3000]) { g.fillText(v, 2, y(v) + 4); g.globalAlpha = .25; g.fillRect(40, y(v), w - 40, 1); g.globalAlpha = 1; } g.fillText('Hz', 2, 14); g.textAlign = 'right'; for (const v of [100, 200, 300, 400]) g.fillText(v, w - 2, h - v / 500 * h * .45); g.textAlign = 'left';
  S.frames.forEach((f, i) => { if (!f[3]) return; const x = 42 + i / 120 * (w - 80); g.fillStyle = pick('#6b7280', '#8d96a3'); if (f[4]) g.fillRect(x, h - f[4] / 500 * h * .45, 4, 3); g.fillStyle = pick('#c2410c', '#ff9a62'); g.fillRect(x, y(f[7]) - 1, 4, 4); g.fillRect(x, y(f[8]) - 1, 4, 4); g.fillStyle = pick('#0b5cad', '#6db3ff'); g.fillRect(x, y(f[5]) - 1, 4, 4); g.fillRect(x, y(f[6]) - 1, 4, 4); });
}

// ---------------------------------------------------------------- design
$('preset').replaceChildren(...Object.keys(PRESETS).map(k => new Option(k, k)));
$('preset').onchange = () => setDesign(clone(PRESETS[$('preset').value]));
$('dfile').onchange = guard(async () => { const f = $('dfile').files[0]; if (!f) return; let d; try { d = JSON.parse(await f.text()); } catch { throw new Error('This file is not a design: it does not hold JSON.'); } const bad = check(d); if (bad.length) throw new Error(bad.join('\n')); setDesign(d); });
function setDesign(d) { S.design = d; drawDesign(); readiness(); if (live()) S.io.configure(engineConfig()); }
const F = {
  within: [['prompts', 'Prompts, separated by semicolons'], ['blocks', 'Blocks'], ['control', 'Control trials per block'], ['mels', 'Distance of the shift toward each neighboring vowel, mels'], ['c.f1', 'F1 shift, % (one up and one down trial per block)'], ['c.f2', 'F2 shift, %'], ['c.cents', 'Pitch shift, cents'], ['on0', 'Earliest onset after voice onset, ms'], ['on1', 'Latest onset, ms'], ['durMs', 'Shift length, ms (empty: to the end)'], ['rampMs', 'Ramp at onset, ms'], ['followMs', 'Voice needed after the onset, ms'], ['recordMs', 'Time to start speaking, ms'], ['noise', 'Masking noise in all trials, dB relative to the voice (empty: none)'], ['seed', 'Seed of the random order']],
  sustained: [['prompts', 'Prompts, separated by semicolons'], ['baseline', 'Baseline trials'], ['ramp', 'Ramp trials'], ['hold', 'Hold trials'], ['washout', 'Washout trials'], ['s.f1', 'F1 shift, %'], ['s.f2', 'F2 shift, %'], ['s.cents', 'Pitch shift, cents'], ['probeEvery', 'Noise probe after every … trials (0: none)'], ['recordMs', 'Recording per trial, ms'], ['noise', 'Masking noise in all trials, dB relative to the voice (empty: none)'], ['seed', 'Seed of the random order']],
};
const getD = (d, k) => k === 'prompts' ? d.prompts.join('; ') : k === 'on0' ? d.onsetMs[0] : k === 'on1' ? d.onsetMs[1] : k[1] === '.' ? (o => k[2] === 'f' ? Math.round(o[k.slice(2)] * 1000) / 10 : o[k.slice(2)])(k[0] === 'c' ? d.conditions[0] : d.shift) : d[k] ?? (k === 'followMs' ? 1000 : '');
function setD(d, k, v) {
  const n = v === '' ? null : Number(v); if (k === 'prompts') d.prompts = v.split(';').map(s => s.trim()).filter(Boolean); else if (k === 'on0' || k === 'on1') d.onsetMs[+k[2]] = n;
  else if (k[1] === '.') { const p = k.slice(2), val = p[0] === 'f' ? n / 100 : n; if (k[0] === 's') d.shift[p] = val; else for (const c of d.conditions) c[p] = c.label === 'down' ? -val : val; } else d[k] = n;
}
function drawDesign() {
  const d = S.design, simple = d.kind === 'sustained' || (d.conditions.length === 2 && d.conditions[0].label === 'up' && d.conditions[1].label === 'down' && ['f1', 'f2', 'cents'].every(k => Math.abs(d.conditions[0][k] + d.conditions[1][k]) < 1e-9));
  $('dform').replaceChildren(...F[d.kind].filter(([k]) => k === 'mels' ? d.toward : (simple && !d.toward) || k[1] !== '.').map(([k, t]) => { const l = document.createElement('label'), i = document.createElement('input'); i.type = k === 'prompts' ? 'text' : 'number'; i.step = 'any'; i.value = getD(d, k); i.id = 'd_' + k.replace('.', '_'); i.onchange = () => { setD(d, k, i.value); summary(); if (live()) S.io.configure(engineConfig()); }; l.append(t, i); return l; })); summary();
}
function summary() {
  const d = active(), bad = check(d); $('strip').replaceChildren(); if (bad.length) { $('dsum').textContent = bad.join('\n'); return; }
  const l = makeTrials(d), min = l.reduce((s, t) => s + trialMs(t), 0) / 60000; const n = {}; for (const t of l) n[t.phase === 'test' ? t.condition : t.phase] = (n[t.phase === 'test' ? t.condition : t.phase] ?? 0) + 1;
  $('dsum').textContent = `${l.length} trials, about ${minutes(Math.ceil(min))} of recording: ${Object.entries(n).map(([k, v]) => `${v} ${k}`).join(', ')}.${needsPitch(d) ? ` The pitch shift adds ${(500 / S.cfg.f0Floor + .3).toFixed(1)} ms of delay to every trial, control trials included.` : ''}${d.toward ? ` Shifts move F1 and F2 together, toward "bad" or toward "bid". The directions come from the speaker's own vowels${S.vowels?.ok ? '.' : ', which are recorded in Voice.'}` : ''}`;
  $('strip').append(...l.map(t => { const i = document.createElement('i'), v = t.shift.f1 || t.shift.f2 || t.shift.cents; i.className = t.condition === 'probe' ? 'pr' : v > 0 ? 'up' : v < 0 ? 'dn' : ''; return i; }));
}
$('dsave').onclick = () => download(new Blob([JSON.stringify(S.design, null, 1)], { type: 'application/json' }), `design_${S.design.name.replace(/\W+/g, '-').toLowerCase()}.json`);
function download(blob, name) { const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 60000); }

// ---------------------------------------------------------------- run
/* 'eh (as in "bed"), held' is shown as a large "eh" with the rest below it. */
function split(p) { const m = /^\s*([^(]+?)\s*(\(.*)?$/.exec(p); return m ? [m[1], (m[2] ?? '').replace(/^\(|\)/g, '').trim()] : [p, '']; }
const code = () => $('who').value.trim().replace(/[^A-Za-z0-9]/g, '');
const held = d => d.kind === 'within' ? 'A sound to say will appear here. Wait for it, then say it in your normal voice and hold it until the bar is full.' : 'A word will appear here. Say it once, at once, in your normal voice.';
function readiness() {
  if (S.running) return true; const no = [], l = [], bad = check(S.design); if (!live()) no.push('Start audio (Setup).'); else { if (S.muted) no.push('The sound is muted. Press Unmute.'); if (!S.levelSet) no.push('Set the sound level (Setup).'); } if (!code()) no.push('Enter a participant code (Voice).'); no.push(...bad); if (S.design.toward && !S.vowels?.ok) no.push('Record the vowels of this speaker (Voice).'); if (live() && S.io.agc === 'on') no.push('The browser keeps automatic gain control on, which changes the level of the voice. Use another browser or microphone.');
  if (!S.cal?.ok) l.push('The settings for this speaker have not been measured (Voice).'); if (!S.levels) l.push('The voice level has not been checked (Setup), so background noise is not lowered between words.'); else if (S.gain > highest()) l.push(`The level of the page is above the highest useful level for this voice, ${highest()} dB (Setup). The page will limit the sound.`); if (!S.delay) l.push('The delay of this device has not been measured (Setup). Response latencies cannot be corrected without it.'); const soft = S.gain + (S.delay?.gainDb ?? NaN); if (soft < -20) l.push(`At this level, the voice at the earpiece is about ${-soft.toFixed(0)} dB softer than at the microphone and may not be heard (Setup).`); if (S.leak?.found) l.push('The microphone picks up the headphones (Setup).'); if (S.io.warnings?.length && live()) l.push(...S.io.warnings);
  $('ready').textContent = [no.length ? `Before the start:\n${no.join('\n')}` : '', l.length ? `Check:\n${l.join('\n')}` : ''].filter(Boolean).join('\n\n'); $('go').disabled = !!no.length || S.busy; $('go').textContent = S.session?.over ? 'New session' : 'Start';
  if (!bad.length) { const t = makeTrials(active()); $('plan').textContent = `Participant ${code() || 'not entered'}. ${S.design.name}, ${t.length} trials, about ${minutes(Math.ceil(t.reduce((s, q) => s + trialMs(q), 0) / 60000))}. Level ${S.gain} dB. ${S.delay ? `Delay ${(S.delay.medianMs + (needsPitch(S.design) ? 500 / S.cfg.f0Floor + .3 : 0)).toFixed(0)} ms.` : 'Delay not measured.'}`; }
  if (!S.session?.over) { $('prompt').textContent = ''; $('cue').textContent = `${held(S.design)} Your voice may sound different in the headphones. Keep speaking normally. To stop at any time, press Esc.`; } return !no.length;
}
const meta = () => ({ participant: S.session.who, started: S.session.started, design: S.session.design, engine: S.io.config, gainDb: S.gain, processingDelayMs: S.io.delayMs, deviceDelay: S.delay, delaySearch: S.search, leakage: S.leak, device: S.io.device, calibration: S.cal, vowels: S.vowels, soundLevel: S.spl, levels: S.levels, noiseDb: S.noiseDb, page: { version: 3 } });
async function runSession() {
  if (!readiness()) return; if (!S.delay && !S.skip) { S.skip = true; say('The delay of this device has not been measured. Measure it first (Setup, Delay and gain, 6 s), since it changes when the voice or the devices change. To go on without it, press Start again.'); return; } S.skip = false; stopListening(); hear(false); S.busy = S.running = true; await S.io.configure(engineConfig());
  const said = S.cal?.ok ? S.cal.speechDb : S.levels?.speechDb; if (Number.isFinite(said)) S.noiseDb = Math.max(-60, Math.min(-20, Math.round(said + S.gain)));      // masking noise at the level of the voice
  const started = new Date(), list = makeTrials(active()), id = started.toISOString(), who = code(); let info;
  S.session = { id, who, started: id, design: clone(active()), total: list.length, done: [], stopped: false, paused: false, over: false }; let saved = true; info = meta();
  const keep = async () => { info = live() ? meta() : info; S.session.meta = info; try { await store.saveSession({ id, who, started: id, name: S.design.name, n: S.session.done.length, total: list.length, meta: info }); } catch { saved = false; } }; await keep();
  if (!saved) say('This browser does not allow storage, so the session is kept in memory only. Download it before closing the page.');
  document.body.classList.add('session'); audioState(); $('go').disabled = true; $('toresults').hidden = true; $('pause').disabled = $('end').disabled = false; $('cue').textContent = ''; let quiet = 0, limited = 0; const hold = S.design.kind === 'within', noise = Number.isFinite(S.design.noise) ? { mode: 'noise', noiseDb: Math.max(-70, Math.min(-20, S.noiseDb + S.design.noise)) } : null; S.io.monitor(noise);
  try {
    for (const def of list) {
      for (let attempt = 1, silent = 0, again = true; again; attempt++) {
        again = false; $('phase').textContent = `Trial ${def.index} of ${list.length}`; $('prompt').textContent = $('cue').textContent = '';
        if (S.session.paused || !$('auto').checked) { $('hint').textContent = 'Paused. Press Continue or the space bar.'; const g = $('go'); g.textContent = 'Continue'; g.disabled = false; g.focus(); S.io.monitor(null); await new Promise(r => { S.next = r; if (S.session.stopped) { S.next = null; r(); } }); if (live()) S.io.monitor(noise); g.disabled = true; g.textContent = 'Start'; S.session.paused = false; if (S.muted && !S.session.stopped) mute(false); } else await sleep(500 + 400 * Math.random());
        if (S.session.stopped) return; $('hint').textContent = ''; if (S.session.paused) { again = true; attempt--; continue; }
        if (!await silence()) { again = true; attempt--; continue; }
        const [big, small] = split(def.prompt); $('prompt').textContent = big; $('cue').textContent = small; S.cut = false; let stop = () => {}; if (hold) { $('hint').textContent = 'Say it now, and hold it until the bar is full.'; S.io.onvoice = m => { stop(); stop = m.on ? bar('bar', m.holdMs, m.sinceMs) : () => {}; }; } else stop = bar('bar', def.recordMs);
        const noiseDb = noise && def.mode === 'voice+noise' ? noise.noiseDb : S.noiseDb;
        let rec; try { rec = await S.io.trial(def, noiseDb, noise); } finally { stop(); S.io.onvoice = null; $('hint').textContent = ''; }
        const t = assemble(def, attempt, rec.chunks, rec.events, S.io.ctx.sampleRate, S.io.config.pitchPath ? S.io.delayMs / 1000 * S.io.ctx.sampleRate : 0), stopped = S.session.stopped; t.muted ||= S.cut || S.muted; t.noiseDb = def.mode === 'voice' ? null : noiseDb; $('prompt').textContent = $('cue').textContent = ''; if (stopped && !t.muted) return; S.session.done.push(t);
        if (saved) { try { await store.saveTrial(id, S.session.done.length, t); await keep(); } catch (e) { saved = false; say(`Storage failed (${e?.message ?? 'full'}). The session goes on in memory; download it before closing the page.`); } }
        if (S.session.stopped) return; if (t.muted) { again = true; continue; }
        // Hints come between trials, so that they do not distract during one.
        let hint = ''; if (t.voiceOnset !== null) { quiet = 0; const d = S.cal?.ok ? trialLevel(t) - S.cal.speechDb : 0; hint = t.peak > .98 || d > 8 ? 'A little softer, please.' : d < -8 ? 'A little louder, please.' : '';
          if (hold && quality(t).some(r => ['early', 'brief', 'short'].includes(r))) { again = ++silent < 2; hint = `Hold the sound until the bar is full.${again ? ' The same item comes again.' : ''}`; }
          limited = limiting(t).median < -3 ? limited + 1 : 0; if (limited >= 3) { limited = 0; S.session.paused = true; say(`The page limited the voice in three trials in a row, so the feedback is softer than set. Ask for a softer voice and press Continue, or end the session and lower the level (Setup)${S.levels ? `; ${highest()} dB suits the voice check` : ''}.`); } }
        else { again = ++silent < 2; hint = again ? 'No voice was heard. The same item comes again.' : 'No voice was heard.'; if (++quiet >= 4) { say('No voice was heard in four recordings. Check the microphone and the level threshold (Voice), then press Continue.'); quiet = 0; S.session.paused = true; } }
        if (hint) { $('hint').textContent = hint; await sleep(1500); }
      }
    }
  } finally {
    S.busy = S.running = false; S.session.over = true; S.next = null; if (live()) S.io.monitor(null); document.body.classList.remove('session'); $('pause').disabled = $('end').disabled = true; $('end').textContent = 'End session'; $('phase').textContent = ''; $('prompt').textContent = S.session.stopped ? 'Stopped' : 'Finished'; $('cue').textContent = 'Thank you. Please tell the researcher.'; $('hint').textContent = ''; $('toresults').hidden = !S.session.done.length; audioState();
  }
}
$('go').onclick = guard(async () => { if (S.next) { const n = S.next; S.next = null; n(); } else if (!S.busy) await runSession(); });
$('pause').onclick = () => { if (S.running) S.session.paused = true; $('hint').textContent = 'The session pauses after this trial.'; };
$('end').onclick = () => { if (!S.running) return; const b = $('end'); if (b.textContent === 'End session') { b.textContent = 'End now?'; setTimeout(() => { b.textContent = 'End session'; }, 5000); return; } S.session.stopped = true; S.io.cancel(); S.next?.(); S.next = null; };
$('toresults').onclick = guard(async () => { const id = S.session.id; show('data'); await sessions(id); });
/* Waits until no voice has been heard for 250 ms, so that a trial never starts within a sound. */
async function silence(id = 'hint') {
  const c0 = S.clock, fs = S.io.ctx?.sampleRate ?? 48000, long = s => S.clock - c0 > s * fs; let asked = false;
  const run = S.running ? S.session : {}; while (live() && !run.stopped && !run.paused) {
    if (!(S.clock - (S.voicedAt ?? -Infinity) < .25 * fs)) { if (asked) { $(id).textContent = ''; await sleep(400); } return true; }
    if (!asked && long(1)) { asked = true; $(id).textContent = 'Please stop speaking, and wait for the next sound.'; }
    if (long(8)) { say('The page hears a voice between the trials. If nobody is speaking, record the settings for this speaker again (Voice). Press Continue to go on.'); run.paused = true; } await sleep(40);
  } return false;
}
document.addEventListener('keydown', e => { if (e.code === 'Space' && S.next && !/INPUT|TEXTAREA|SELECT|BUTTON/.test(e.target.tagName)) { e.preventDefault(); $('go').click(); } if (e.key === 'Escape' && live() && !S.muted) mute(true); });
addEventListener('beforeunload', e => { if (S.running) e.preventDefault(); });

// ---------------------------------------------------------------- results
const loadSession = async s => s.memory ? S.session.done : await store.loadTrials(s.id);
async function sessions(open) {
  const box = $('sessions'); let l = []; try { l = await store.listSessions(); } catch { /* memory only */ }
  if (S.session && !l.some(s => s.id === S.session.id)) l.push({ ...S.session, name: S.session.design.name, n: S.session.done.length, memory: true }); l.sort((a, b) => b.started.localeCompare(a.started));
  if (!l.length) { box.textContent = 'No sessions yet.'; $('results').hidden = true; return; }
  box.replaceChildren(...l.map(s => {
    const d = el('div', undefined, 'sess'), t = el('div', `Participant ${s.who}, ${s.name}, ${new Date(s.started).toLocaleString()}: ${s.n} recordings${s.downloaded ? '' : ', not downloaded'}`), r = el('button', 'Results'), b = el('button', 'Download'), c = el('button', 'Download without sound'), x = el('button', 'Delete');
    r.onclick = guard(() => results(s)); r.disabled = !s.n;
    const save = (k, sound) => guard(async () => {
      const name = k.textContent; b.disabled = c.disabled = true; try {
        const tr = await loadSession(s); if (!tr.length) throw new Error('This session holds no recordings.'); const n = makeTrials(s.meta.design).length;
        if (!sound) s.R ??= await analyze(tr, s.meta, f => { k.textContent = `Measuring, ${Math.round(f * 100)}%`; });
        download(new Blob(await exportZip(s.meta, tr, { sound, results: { quality: tally(tr, s.meta, n), ...(s.R ? { response: s.R } : {}) } }), { type: 'application/zip' }), `sub-${s.who}_${s.started.replace(/[-:]/g, '').slice(0, 15)}${sound ? '' : '_no-sound'}.zip`); if (sound && !s.memory) { const { memory, ...q } = s; await store.saveSession({ ...q, downloaded: true }).catch(() => {}); } if (sound) t.textContent = t.textContent.replace(', not downloaded', '');
      } finally { k.textContent = name; b.disabled = c.disabled = false; }
    }); b.onclick = save(b, true); c.onclick = save(c, false);
    x.onclick = guard(async () => { if (x.textContent === 'Delete') { x.textContent = 'Delete for good'; x.className = 'stop'; setTimeout(() => { x.textContent = 'Delete'; x.className = ''; }, 5000); return; } if (!s.memory) await store.deleteSession(s.id); if (S.session?.id === s.id) S.session = null; $('results').hidden = true; sessions(); });
    c.disabled = b.disabled = !s.n; d.append(t, r, b, c, x); if (s.id === open) queueMicrotask(() => r.click()); return d;
  }));
}
const pct = v => Number.isFinite(v) ? `${v.toFixed(0)}%` : 'not found', PHASE = { control: 'Control', up: 'Shift up', down: 'Shift down', baseline: 'Baseline', ramp: 'Ramp', hold: 'Hold', washout: 'Washout', probe: 'Noise probe' };
let names = PHASE; const namesOf = d => d.toward ? { ...PHASE, ...Object.fromEntries(d.conditions.map(c => [c.label, `Toward "${VOWELS[c.vowel].word}"`])) } : PHASE;
function table(head, rows, caption) { const t = el('table', undefined, 'data'); if (caption) t.append(el('caption', caption)); if (head) { const h = el('thead'), r = el('tr'); for (const c of head) { const d = el('th', c); d.scope = 'col'; r.append(d); } h.append(r); t.append(h); } const b = el('tbody'); b.append(...rows.map(r => row(r))); t.append(b); return t; }
async function results(s) {
  const box = $('results'), ticket = S.ticket = {}; names = namesOf(s.meta.design); box.hidden = false; const wait = el('p', 'Computing', 'out'); wait.setAttribute('role', 'status'); const h = el('h2', `Participant ${s.who}, ${s.name}`); h.tabIndex = -1; box.replaceChildren(h, wait); h.focus(); await sleep(20);
  const tr = await loadSession(s), planned = makeTrials(s.meta.design), Q = tally(tr, s.meta, planned.length), want = {}; for (const t of planned) { const k = t.phase === 'test' ? t.condition : t.condition === 'probe' ? 'probe' : t.phase; want[k] = (want[k] ?? 0) + 1; }
  const share = Q.usable / Math.max(1, Q.planned); wait.textContent = `${share >= .8 ? 'Usable' : 'Check before use'}: ${Q.usable} of ${Q.planned} trials can be used.`; wait.className = 'verdict'; for (const [head, L] of [['Excluded', EXCLUDE], ['Kept, but check', CHECK], ['Notes', null]]) { const ul = el('ul', undefined, 'plain'), items = L ? Object.keys(L).filter(k => Q.count[k]).map(k => `${L[k]}: ${Q.count[k]} ${Q.count[k] === 1 ? 'trial' : 'trials'}`) : Q.notes; if (items.length) { ul.append(...items.map(n => el('li', n))); box.append(el('h3', head), ul); } }
  box.append(table(['Condition', 'Planned', 'Recorded', 'Usable'], Object.entries(want).map(([k, n]) => [names[k] ?? k, n, Q.cond[k]?.recorded ?? 0, Q.cond[k]?.usable ?? 0])));
  const busy = el('p', 'Measuring the voice', 'out'); box.append(busy); const R = s.R ??= await analyze(tr, s.meta, f => { if (S.ticket === ticket) busy.textContent = `Measuring the voice, ${Math.round(f * 100)}%`; }); if (S.ticket !== ticket) return; busy.remove(); S.result = R;
  if (R.few) { box.append(el('p', `${R.few} No response can be shown.`)); return; } draw1(box, R);
}
function draw1(box, R) {
  const c = chart(R, Math.max(420, Math.min(820, box.clientWidth || 720)), 320, R.which === 'vector' ? { up: 'bad', down: 'bid' } : undefined), fig = el('figure'), cap = el('figcaption', c.title), read = el('p', '', 'note read'); fig.innerHTML = c.svg; fig.prepend(cap); const G = R.groups;
  if (R.kind === 'within') { const k = el('p', undefined, 'key'); for (const [n, t] of [['up', names.up], ['down', names.down]]) if (G[n]) k.append(el('span', `${t} (${G[n].n} trials)`, n)); k.append(' Bands: 95% confidence. Positive values oppose the shift.'); fig.append(k); } else fig.append(el('p', 'One point per trial, 50 to 110 ms after voice onset, before feedback of the same trial can act. Positive values oppose the shift.', 'note'));
  read.textContent = 'Point at the chart for values.'; fig.append(read); box.append(fig); const svg = fig.querySelector('svg'), hit = fig.querySelector('#hit'), cross = fig.querySelector('#cross');
  hit.onpointermove = e => { const b = svg.getBoundingClientRect(), v = c.at((e.clientX - b.left) / b.width * svg.viewBox.baseVal.width); let at, text; if (R.kind === 'within') { const i = Math.max(0, Math.min(R.timeMs.length - 1, Math.round((v + 300) / 5))); at = R.timeMs[i]; text = `${at} ms: ${['up', 'down'].filter(k => G[k]).map(k => `${names[k].toLowerCase()} ${pct(G[k].curve[i])}`).join(', ')}`; } else { const t = R.trials.filter(t => !t.probe).reduce((a, q) => Math.abs(q.index - v) < Math.abs(a.index - v) ? q : a); at = t.index; text = `Trial ${at}, ${t.phase}: ${pct(t.early)} early, ${pct(t.middle)} in the middle of the vowel`; } cross.setAttribute('x1', c.x(at)); cross.setAttribute('x2', c.x(at)); cross.setAttribute('visibility', 'visible'); read.textContent = text; };
  hit.onpointerleave = () => { cross.setAttribute('visibility', 'hidden'); read.textContent = 'Point at the chart for values.'; };
  const ci = a => a.every(Number.isFinite) ? ` (${a.map(v => v.toFixed(0)).join(' to ')})` : '', name = { f1: 'F1', f2: 'F2', f0: 'pitch', vector: 'F1 and F2, in mels along the direction of each shift' }[R.which];
  if (R.kind === 'within') {
    box.append(table(['Response, % of the shift', 'At 300 ms', 'At 750 to 900 ms', 'Latency'], [['all', 'Both directions'], ['up', names.up], ['down', names.down]].filter(([k]) => G[k]).map(([k, t]) => [t, pct(G[k].comp300) + ci(G[k].ci300), pct(G[k].compEnd) + ci(G[k].ciEnd), G[k].ci300[0] > 0 && Number.isFinite(G[k].latencyMs) ? `${G[k].latencyMs.toFixed(0)} ms` : 'not clear']), '95% confidence intervals in parentheses')); box.append(el('p', R.corrected ? 'Latency is measured from the time the shift reached the ear.' : 'Latency includes the delay of the device, which was not measured.', 'note'));
    const d = el('details'); d.append(el('summary', 'Values of the chart'), table(['Time, ms', ...['up', 'down'].filter(k => G[k]).map(k => names[k])], R.timeMs.map((t, i) => [t, i]).filter(([t]) => t % 50 === 0).map(([t, i]) => [t, ...['up', 'down'].filter(k => G[k]).map(k => pct(G[k].curve[i]))]))); box.append(d);
  } else {
    box.append(table(['Measure', '% of the shift'], [['Adaptation, last 10 hold trials', pct(R.adaptation)], ['Aftereffect, first 5 washout trials', pct(R.aftereffect)], ['Standard deviation of baseline trials', pct(R.baselineSd)]])); const d = el('details'); d.append(el('summary', 'Values of the chart'), table(['Trial', 'Phase', 'Early', 'Middle'], R.trials.filter(t => !t.probe).map(t => [t.index, PHASE[t.phase], pct(t.early), pct(t.middle)]))); box.append(d);
  }
  box.append(el('p', `Responses in ${name}, computed on this device by the method of analysis/analyze.py. For high voices, F1 responses can be off by up to a quarter of their size.`, 'note'));
}
$('preset').value = S.design.name; devices(); drawConfig(); drawDesign(); audioState(); show('setup'); globalThis.navigator?.mediaDevices?.addEventListener?.('devicechange', devices);
if (new URLSearchParams(globalThis.location?.search ?? '').has('simulate')) import('../test/page-sim.js?v=993bd76').then(m => { m.install(S); devices(); readiness(); });       // a simulated speaker, for trying the page
