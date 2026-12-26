import { AudioIO } from './audio.js';
import { VOICES, calibrate } from './calibrate.js';
import { PRESETS, trials as makeTrials, check, needsPitch } from './design.js';
import { assemble, exportZip } from './session.js';
import * as store from './store.js';

const $ = id => document.getElementById(id), clone = o => JSON.parse(JSON.stringify(o)), sleep = ms => new Promise(r => setTimeout(r, ms));
const S = { io: new AudioIO(), gain: -30, voice: 'low', cfg: { order: 17, prior: [591, 1314], thresholdDb: -45, f0Floor: 70, f0Ceil: 260, lookaheadMs: 0, winMs: 20, liftMs: -0.65, analysisHz: 16000, levelMatch: true },
  design: clone(PRESETS['F1 within trials']), cal: null, delay: null, leak: null, spl: null, session: null, busy: false, frames: [], noiseDb: -40, listening: false };
globalThis.bp = S;                                          // for inspection in the console

const say = (t, warn = true) => { const m = $('msg'); m.hidden = !t; m.textContent = t ?? ''; if (t && !warn) m.style.borderColor = m.style.color = 'inherit'; else m.style.borderColor = m.style.color = ''; };
const guard = f => async (...a) => { say(''); try { await f(...a); } catch (e) { say(e.message || String(e)); } };
const live = () => !!S.io.node;

// ---------------------------------------------------------------- steps
function show(step) {
  for (const b of $('steps').children) b.setAttribute('aria-current', b.dataset.step === step);
  for (const s of document.querySelectorAll('main > section')) s.hidden = s.id !== step;
  if (step !== 'listen') stopListening(); if (step === 'data') sessions(); if (step === 'run') readiness(); if (step === 'design') drawDesign(); if (step === 'voice') drawConfig();
}
$('steps').onclick = e => { if (e.target.dataset.step && !S.busy) { say(''); show(e.target.dataset.step); } };

// ---------------------------------------------------------------- set-up
async function devices() {
  try { const { inputs, outputs } = await AudioIO.devices(); for (const [id, l] of [['input', inputs], ['output', outputs]]) { const was = $(id).value; $(id).replaceChildren(new Option('Default', ''), ...l.filter(d => d.deviceId && d.deviceId !== 'default').map(d => new Option(d.label || 'Unnamed device', d.deviceId))); $(id).value = was; } $('output').closest('label').hidden = !('setSinkId' in (globalThis.AudioContext?.prototype ?? {})); } catch { /* names appear after permission */ }
}
const engineConfig = () => ({ ...S.cfg, gainDb: S.gain, ceilingDb: ceiling(), pitchPath: needsPitch(S.design) });
const ceiling = () => S.spl ? Math.min(-6, S.spl.max - S.spl.offset + 3) : -12;       // peak of a sine at the largest level allowed
$('phones').onchange = () => { $('start').disabled = !$('phones').checked; };
$('start').onclick = guard(async () => {
  if (live()) { await S.io.stop(); audioState(); return; }
  await S.io.start({ inputId: $('input').value, outputId: $('output').value, config: engineConfig() }); S.delay = S.leak = null; audioState(); devices();
  if (S.io.warnings.length) say(S.io.warnings.join('\n'));
});
S.io.onerror = m => { say(m); audioState(); };
function audioState() {
  const on = live(); $('start').textContent = on ? 'Stop audio' : 'Start audio'; for (const id of ['delay', 'leak', 'up', 'down', 'calnoise', 'cal', 'hearon', 'panic', 'apply', 'go']) $(id).disabled = !on;
  $('devinfo').hidden = !on; if (!on) { $('line').textContent = 'Audio is off'; return; }
  const d = S.io.device, f = v => Number.isFinite(v) ? `${v.toFixed(1)} ms` : 'not reported';
  $('devinfo').textContent = `Input: ${d.input || 'unnamed'}\nSampling rate: ${d.sampleRate} Hz\nLatency reported by the browser: ${f(d.baseLatencyMs)} processing, ${f(d.outputLatencyMs)} output\nEcho cancellation, noise suppression, and gain control: ${S.io.warnings.length ? 'on' : 'off'}`;
  readiness();
}
$('panic').onclick = guard(async () => { S.gain = -60; gain(); S.io.monitor(null); if (S.listening) stopListening(); });
function gain() { $('gain').textContent = `${S.gain} dB`; if (live()) S.io.setGain(S.gain); }
$('up').onclick = () => { S.gain = Math.min(20, S.gain + 2); gain(); hearBriefly(); };
$('down').onclick = () => { S.gain = Math.max(-60, S.gain - 2); gain(); hearBriefly(); };
let brief; function hearBriefly() { if (S.busy || S.listening) return; S.io.monitor({ mode: 'voice' }); clearTimeout(brief); brief = setTimeout(() => { if (!S.listening && !S.busy) S.io.monitor(null); }, 15000); }
async function sweeps(kind) {
  S.busy = true; try { $('delayout').textContent = 'Playing sweeps…'; return await S.io.delayTest(kind === 'leak' ? -34 : -24); } finally { S.busy = false; }
}
$('delay').onclick = guard(async () => {
  const r = S.delay = await sweeps('delay'); const p = S.io.delayMs;
  $('delayout').textContent = r.ok ? `Device round trip: ${r.medianMs.toFixed(1)} ms (${r.minMs.toFixed(1)} to ${r.maxMs.toFixed(1)}, ${r.used} of ${r.count} sweeps).\nProcessing on this page: ${p.toFixed(1)} ms.\nDelay from mouth to ear: about ${(r.medianMs + p).toFixed(1)} ms. ${verdict(r.medianMs + p)}` : `The sweeps were not found in the microphone signal (match ${r.match.toFixed(2)}). Move the earpiece onto the microphone or raise the system volume, and repeat.`;
  if (!r.ok) S.delay = null; readiness();
});
export const verdict = ms => ms <= 25 ? 'This is within the range of laboratory systems (11 to 39 ms).' : ms <= 40 ? 'This is near the upper end of laboratory systems (11 to 39 ms).' : ms < 75 ? 'This is longer than laboratory systems (11 to 39 ms). Adaptation may be reduced, and speech is disturbed from about 50 ms.' : 'This is too long. At 75 ms and more, adaptation to shifted formants fell by about half in one study.';
$('leak').onclick = guard(async () => {
  const r = S.leak = await sweeps('leak');
  $('delayout').textContent = r.ok ? `The microphone picks up the headphones at ${r.returnDb.toFixed(0)} dB relative to what was sent. Use closed headphones, or place the microphone farther from them.` : 'No leakage was found at this level.'; S.leak = { found: r.ok, returnDb: r.ok ? r.returnDb : null, match: r.match };
});
$('calnoise').onclick = guard(async () => { S.busy = true; await S.io.configure({ ...engineConfig(), ceilingDb: -12 }); S.io.monitor({ mode: 'noise', noiseDb: -40 }); await sleep(6000); S.io.monitor(null); S.busy = false; });
$('spl').onchange = $('splmax').onchange = guard(async () => {
  const v = parseFloat($('spl').value), max = Math.min(90, parseFloat($('splmax').value) || 85); if (!Number.isFinite(v)) { S.spl = null; $('splout').textContent = ''; } else { S.spl = { reading: v, noiseDb: -40, offset: v + 40, max, weighting: 'A' }; $('splout').textContent = `0 dB full scale corresponds to ${(v + 40).toFixed(1)} dB(A) for this noise. Output is limited to about ${max} dB(A).`; }
  if (live()) await S.io.configure(engineConfig());
});

// ---------------------------------------------------------------- voice
$('kind').replaceChildren(...Object.entries(VOICES).map(([k, v]) => new Option(v.label, k)));
$('kind').onchange = () => { S.voice = $('kind').value; const v = VOICES[S.voice]; Object.assign(S.cfg, { order: v.order, prior: [...v.prior], f0Floor: v.f0[0], f0Ceil: v.f0[1] }); S.cal = null; $('calout').textContent = ''; drawConfig(); if (live()) S.io.configure(engineConfig()); };
const CFG = [['order', 'Prediction order', 1], ['prior0', 'F1 prior, Hz', 1], ['prior1', 'F2 prior, Hz', 1], ['thresholdDb', 'Level threshold, dB full scale', .5], ['f0Floor', 'Lowest pitch, Hz', 1], ['f0Ceil', 'Highest pitch, Hz', 1], ['lookaheadMs', 'Look-ahead for moving formants, ms', 1], ['winMs', 'Analysis window, ms', 1], ['analysisHz', 'Analysis rate, Hz (16000 or 12000)', 4000]];
const LIM = { order: [8, 20], prior0: [150, 1200], prior1: [500, 3500], thresholdDb: [-90, -5], f0Floor: [50, 400], f0Ceil: [100, 700], lookaheadMs: [0, 20], winMs: [10, 40], analysisHz: [12000, 16000] };
const getC = k => k.startsWith('prior') ? S.cfg.prior[+k[5]] : S.cfg[k];
function drawConfig() { $('cfg').replaceChildren(...CFG.map(([k, t, step]) => { const l = document.createElement('label'), i = document.createElement('input'); i.type = 'number'; i.step = step; i.value = getC(k); i.dataset.k = k; l.append(t, i); return l; })); $('calprompt').textContent = `Say these several times, and hold each vowel for about a second: ${S.design.prompts.join(', ')}.`; }
$('apply').onclick = guard(async () => {
  const c = clone(S.cfg); for (const i of $('cfg').querySelectorAll('input')) { const k = i.dataset.k, v = parseFloat(i.value), [a, b] = LIM[k]; if (!(v >= a && v <= b)) throw new Error(`${i.parentNode.firstChild.textContent} must be between ${a} and ${b}.`); if (k.startsWith('prior')) c.prior[+k[5]] = v; else c[k] = v; }
  if (c.f0Ceil < c.f0Floor * 1.3) throw new Error('The highest pitch must be well above the lowest.'); S.cfg = c; await S.io.configure(engineConfig()); say('These values are in use.', false);
});
$('cal').onclick = guard(async () => {
  if (S.busy) return; S.busy = true; $('cal').disabled = true; const p = $('calprompt'), text = p.textContent;
  try {
    clearTimeout(brief); S.io.monitor(null); p.textContent = 'Stay silent.'; await sleep(400); const silence = await S.io.capture(2000); p.textContent = text.replace('Say', 'Now say'); const speech = await S.io.capture(8000);
    p.textContent = 'Computing…'; await sleep(30); const r = calibrate({ fs: S.io.ctx.sampleRate, silence, speech, voice: S.voice }); S.cal = { ...r, voice: S.voice, when: new Date().toISOString() };
    if (r.ok) { Object.assign(S.cfg, r.config); S.noiseDb = Math.max(-60, Math.min(-20, Math.round(r.speechDb + S.gain))); await S.io.configure(engineConfig()); drawConfig(); $('calout').textContent = `Pitch ${r.f0.toFixed(0)} Hz, F1 ${r.f1.toFixed(0)} Hz, F2 ${r.f2.toFixed(0)} Hz (medians). Prediction order ${r.config.order}.\nSpeech ${r.speechDb.toFixed(0)} dB, background ${r.noiseDb.toFixed(0)} dB, threshold ${r.config.thresholdDb.toFixed(0)} dB full scale.`; } else $('calout').textContent = '';
    if (r.warn.length) say(r.warn.join('\n'));
  } finally { p.textContent = text; $('cal').disabled = !live(); S.busy = false; }
});

// ---------------------------------------------------------------- listen
const shiftNow = () => ({ f1: $('s1').value / 100, f2: $('s2').value / 100, cents: +$('s3').value, unit: 'ratio', whole: true, mode: $('hear').value, noiseDb: S.noiseDb });
function sliders() { const s = shiftNow(), g = v => `${v > 0 ? '+' : ''}${v}`; $('o1').textContent = `${g($('s1').value)}%`; $('o2').textContent = `${g($('s2').value)}%`; $('o3').textContent = `${g($('s3').value)} cents`; if (S.listening) S.io.monitor(s); }
for (const id of ['s1', 's2', 's3', 'hear']) $(id).oninput = sliders;
$('zero').onclick = () => { $('s1').value = $('s2').value = $('s3').value = 0; sliders(); };
$('hearon').onclick = guard(async () => { if (S.listening) return stopListening(); S.listening = true; $('hearon').textContent = 'Stop listening'; S.frames = []; await S.io.configure({ ...engineConfig(), pitchPath: true }); S.io.monitor(shiftNow()); draw(); });
function stopListening() { if (!S.listening) return; S.listening = false; $('hearon').textContent = 'Start listening'; if (live()) { S.io.monitor(null); S.io.configure(engineConfig()); } }
let lastLine = 0;
S.io.onframe = (f, m) => {
  if (S.listening) { S.frames.push(Float32Array.from(f)); if (S.frames.length > 120) S.frames.shift(); }
  const now = performance.now(); if (now - lastLine > 200) { lastLine = now; $('line').textContent = f[11] === undefined ? '' : `Input ${f[1].toFixed(0)} dB${m.peak > .98 ? ', too loud' : ''}, output ${Math.max(-99, f[15]).toFixed(0)} dB${f[12] < -1 ? ', limited' : ''}`; }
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
function setDesign(d) { S.design = d; drawDesign(); if (live()) S.io.configure(engineConfig()); }
const F = {
  within: [['prompts', 'Prompts, separated by semicolons'], ['blocks', 'Blocks'], ['control', 'Control trials per block'], ['c.f1', 'F1 shift, % (one up and one down trial per block)'], ['c.f2', 'F2 shift, %'], ['c.cents', 'Pitch shift, cents'], ['on0', 'Earliest onset after voice onset, ms'], ['on1', 'Latest onset, ms'], ['durMs', 'Shift length, ms (empty: to the end)'], ['rampMs', 'Ramp at onset, ms'], ['recordMs', 'Recording per trial, ms'], ['seed', 'Seed of the random order']],
  sustained: [['prompts', 'Prompts, separated by semicolons'], ['baseline', 'Baseline trials'], ['ramp', 'Ramp trials'], ['hold', 'Hold trials'], ['washout', 'Washout trials'], ['s.f1', 'F1 shift, %'], ['s.f2', 'F2 shift, %'], ['s.cents', 'Pitch shift, cents'], ['probeEvery', 'Noise probe after every … trials (0: none)'], ['recordMs', 'Recording per trial, ms'], ['seed', 'Seed of the random order']],
};
const getD = (d, k) => k === 'prompts' ? d.prompts.join('; ') : k === 'on0' ? d.onsetMs[0] : k === 'on1' ? d.onsetMs[1] : k[1] === '.' ? (o => k[2] === 'f' ? Math.round(o[k.slice(2)] * 1000) / 10 : o[k.slice(2)])(k[0] === 'c' ? d.conditions[0] : d.shift) : d[k] ?? '';
function setD(d, k, v) {
  const n = v === '' ? null : Number(v); if (k === 'prompts') d.prompts = v.split(';').map(s => s.trim()).filter(Boolean); else if (k === 'on0' || k === 'on1') d.onsetMs[+k[2]] = n;
  else if (k[1] === '.') { const p = k.slice(2), val = p[0] === 'f' ? n / 100 : n; if (k[0] === 's') d.shift[p] = val; else for (const c of d.conditions) c[p] = c.label === 'down' ? -val : val; } else d[k] = n;
}
function drawDesign() {
  const d = S.design, simple = d.kind === 'sustained' || (d.conditions.length === 2 && d.conditions[0].label === 'up' && d.conditions[1].label === 'down' && ['f1', 'f2', 'cents'].every(k => Math.abs(d.conditions[0][k] + d.conditions[1][k]) < 1e-9));
  $('dform').replaceChildren(...F[d.kind].filter(([k]) => simple || k[1] !== '.').map(([k, t]) => { const l = document.createElement('label'), i = document.createElement('input'); i.type = k === 'prompts' ? 'text' : 'number'; i.step = 'any'; i.value = getD(d, k); i.id = 'd_' + k.replace('.', '_'); i.onchange = () => { setD(d, k, i.value); summary(); if (live()) S.io.configure(engineConfig()); }; l.append(t, i); return l; })); summary();
}
function summary() {
  const d = S.design, bad = check(d); $('strip').replaceChildren(); if (bad.length) { $('dsum').textContent = bad.join('\n'); return; }
  const l = makeTrials(d), min = l.reduce((s, t) => s + t.recordMs + 1200, 0) / 60000; const n = {}; for (const t of l) n[t.phase === 'test' ? t.condition : t.phase] = (n[t.phase === 'test' ? t.condition : t.phase] ?? 0) + 1;
  $('dsum').textContent = `${l.length} trials, about ${Math.ceil(min)} minutes of recording: ${Object.entries(n).map(([k, v]) => `${v} ${k}`).join(', ')}.${needsPitch(d) ? ` The pitch shift adds ${(500 / S.cfg.f0Floor + .3).toFixed(1)} ms of delay to every trial, control trials included.` : ''}`;
  $('strip').append(...l.map(t => { const i = document.createElement('i'), v = t.shift.f1 || t.shift.f2 || t.shift.cents; i.className = t.condition === 'probe' ? 'pr' : v > 0 ? 'up' : v < 0 ? 'dn' : ''; return i; }));
}
$('dsave').onclick = () => download(new Blob([JSON.stringify(S.design, null, 1)], { type: 'application/json' }), `design_${S.design.name.replace(/\W+/g, '-').toLowerCase()}.json`);
function download(blob, name) { const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 60000); }

// ---------------------------------------------------------------- run
function readiness() {
  const l = []; if (!live()) l.push('Start audio in Set-up.'); if (!S.cal?.ok) l.push('The settings for this speaker have not been measured (Voice).'); if (!S.delay) l.push('The delay of this device has not been measured (Set-up). Response latencies cannot be corrected without it.');
  const bad = check(S.design); if (bad.length) l.push(...bad); $('ready').textContent = l.join('\n'); $('go').disabled = !live() || !!bad.length || S.busy; return !bad.length;
}
const meta = () => ({ participant: S.session.who, started: S.session.started, design: S.session.design, engine: S.io.config, gainDb: S.gain, processingDelayMs: S.io.delayMs, deviceDelay: S.delay, leakage: S.leak, device: S.io.device, calibration: S.cal, soundLevel: S.spl, noiseDb: S.noiseDb, page: { version: 1 } });
async function runSession() {
  if (!readiness()) return; stopListening(); clearTimeout(brief); S.busy = true; S.io.reset(); await S.io.configure(engineConfig());
  if (S.cal?.ok) S.noiseDb = Math.max(-60, Math.min(-20, Math.round(S.cal.speechDb + S.gain)));      // masking noise at the level of the voice
  const who = $('who').value.trim().replace(/[^A-Za-z0-9]/g, '') || '01', started = new Date(), list = makeTrials(S.design), id = started.toISOString();
  S.session = { id, who, started: id, design: clone(S.design), done: [], stopped: false, paused: false }; let saved = true;
  const keep = async () => { try { await store.saveSession({ id, who, started: id, name: S.design.name, n: S.session.done.length, total: list.length, meta: meta() }); } catch { saved = false; } }; await keep();
  if (!saved) say('This browser does not allow storage, so the session is kept in memory only. Download it before closing the page.');
  $('go').disabled = true; $('pause').disabled = $('end').disabled = false; let quiet = 0;
  try {
    for (const def of list) {
      for (let attempt = 1; attempt <= 2; attempt++) {
        $('phase').textContent = `Trial ${def.index} of ${list.length}`; $('hint').textContent = ''; $('prompt').textContent = '·'; $('bar').firstElementChild.style.width = '0';
        if (S.session.paused || !$('auto').checked) { $('hint').textContent = 'Press Start or the space bar to go on.'; $('go').disabled = false; await new Promise(r => { S.next = r; }); $('go').disabled = true; S.session.paused = false; } else await sleep(700 + 400 * Math.random());
        if (S.session.stopped) return;
        $('prompt').textContent = def.prompt; const t0 = performance.now(), i = $('bar').firstElementChild, tick = setInterval(() => { i.style.width = `${Math.min(100, (performance.now() - t0) / def.recordMs * 100)}%`; }, 50);
        let rec; try { rec = await S.io.trial(def, S.noiseDb); } finally { clearInterval(tick); }
        const t = assemble(def, attempt, rec.chunks, rec.events, S.io.ctx.sampleRate, S.io.config.pitchPath ? S.io.delayMs / 1000 * S.io.ctx.sampleRate : 0); S.session.done.push(t);
        if (saved) { try { await store.saveTrial(id, S.session.done.length, t); await keep(); } catch (e) { saved = false; say(`Storage failed (${e?.message ?? 'full'}). The session goes on in memory; download it before closing the page.`); } }
        if (t.muted) { say('The page muted itself because the output stayed at its limit, as when headphones feed back into the microphone. Lower the level or check the headphones, then press Start.'); S.io.reset(); S.session.paused = true; }
        if (t.voiceOnset !== null) { quiet = 0; if (t.peak > .98) $('hint').textContent = 'A little softer, please.'; break; }
        $('hint').textContent = 'No voice was heard.'; if (++quiet >= 4) { say('No voice was heard in four recordings. Check the microphone and the level threshold (Voice), then press Start.'); quiet = 0; S.session.paused = true; } await sleep(900);
      }
    }
  } finally { S.busy = false; $('pause').disabled = $('end').disabled = true; $('prompt').textContent = S.session.stopped ? 'Stopped' : 'Finished'; $('phase').textContent = ''; $('hint').textContent = `${S.session.done.length} recordings. Download them under Data.`; $('go').disabled = !live(); S.next = null; }
}
$('go').onclick = guard(async () => { if (S.next) { const n = S.next; S.next = null; n(); } else if (!S.busy) await runSession(); });
$('pause').onclick = () => { if (S.session) S.session.paused = true; $('hint').textContent = 'The session pauses after this trial.'; };
$('end').onclick = () => { if (!S.session) return; S.session.stopped = true; S.io.cancel(); S.next?.(); S.next = null; };
document.addEventListener('keydown', e => { if (e.code === 'Space' && S.next && !/INPUT|TEXTAREA|SELECT|BUTTON/.test(e.target.tagName)) { e.preventDefault(); $('go').click(); } if (e.key === 'Escape' && live()) $('panic').click(); });
addEventListener('beforeunload', e => { if (S.busy && S.session && !S.session.stopped) e.preventDefault(); });

// ---------------------------------------------------------------- data
async function sessions() {
  const box = $('sessions'); let l = []; try { l = await store.listSessions(); } catch { /* memory only */ }
  if (S.session && !l.some(s => s.id === S.session.id)) l.push({ ...S.session, name: S.session.design.name, n: S.session.done.length, memory: true }); l.sort((a, b) => b.started.localeCompare(a.started));
  if (!l.length) { box.textContent = 'No sessions yet.'; return; }
  box.replaceChildren(...l.map(s => {
    const d = document.createElement('div'), t = document.createElement('div'), b = document.createElement('button'), x = document.createElement('button'); d.className = 'sess';
    t.textContent = `Participant ${s.who}, ${s.name}, ${new Date(s.started).toLocaleString()}: ${s.n} recordings`; b.textContent = 'Download'; x.textContent = 'Delete';
    b.onclick = guard(async () => { b.disabled = true; try { const tr = s.memory ? S.session.done : await store.loadTrials(s.id), m = s.memory ? meta() : s.meta; if (!tr.length) throw new Error('This session holds no recordings.'); download(new Blob(exportZip(m, tr), { type: 'application/zip' }), `sub-${s.who}_${s.started.replace(/[-:]/g, '').slice(0, 15)}.zip`); } finally { b.disabled = false; } });
    x.onclick = guard(async () => { if (x.textContent === 'Delete') { x.textContent = 'Delete for good'; x.className = 'stop'; setTimeout(() => { x.textContent = 'Delete'; x.className = ''; }, 5000); return; } if (!s.memory) await store.deleteSession(s.id); if (S.session?.id === s.id) S.session = null; sessions(); });
    d.append(t, b, x); return d;
  }));
}
devices(); drawConfig(); drawDesign(); show('setup');
