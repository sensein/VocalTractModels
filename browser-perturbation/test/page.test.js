/* The page itself, from set-up to download, in jsdom with a simulated speaker.
 * jsdom has no layout or canvas, so this tests logic and not appearance. */
import test from 'node:test'; import assert from 'node:assert/strict'; import fs from 'node:fs';
import { JSDOM } from 'jsdom'; import { fakeAudio } from './fake-audio.js'; import { Speaker } from './speaker.js';
const real = globalThis.setTimeout; globalThis.setTimeout = (f, ms, ...a) => real(f, (ms ?? 0) / 50, ...a);       // the audio here runs faster than real time too
const dom = new JSDOM(fs.readFileSync(new URL('../index.html', import.meta.url), 'utf8').replace(/<script.*<\/script>/, ''), { url: 'http://localhost/', pretendToBeVisual: true }), w = dom.window;
w.HTMLCanvasElement.prototype.getContext = () => null; const blobs = [];
for (const k of ['document', 'Option', 'getComputedStyle', 'requestAnimationFrame']) globalThis[k] = w[k]; globalThis.addEventListener = w.addEventListener.bind(w); w.HTMLAnchorElement.prototype.click = function () { blobs.push([this.download, this.blob]); };
let made; URL.createObjectURL = b => { made = b; return 'blob:x'; }; URL.revokeObjectURL = () => {}; const click0 = w.HTMLAnchorElement.prototype.click; w.HTMLAnchorElement.prototype.click = function () { blobs.push([this.download, made]); };
const $ = id => w.document.getElementById(id), until = async (f, what, ms = 40000) => { const t = Date.now(); while (!f()) { if (Date.now() - t > ms) throw new Error('timed out: ' + what + ' | ' + $('msg').textContent + ' | ' + $('hint').textContent); await new Promise(r => real(r, 5)); } }, change = (e, v) => { e.value = v; e.dispatchEvent(new w.Event('change', { bubbles: true })); };
const sp = new Speaker({ gain: .35 }), PROMPTS = new Set(['bed', 'head']); let mode = '', next = 0;
const { S: A, env } = fakeAudio(h => {
  const v = /^(ih|eh|ae)/.exec($('vowprompt').textContent)?.[1]; if (v && S.io.wait && !sp.speak) { [sp.f1, sp.f2] = { ih: [430, 2010], eh: [580, 1800], ae: [720, 1690] }[v]; sp.utter(200, 1500); } if (!v && sp.vow) { sp.finish(); sp.f1 = 580; sp.f2 = 1800; } sp.vow = !!v;
  if ((mode === 'cal' || mode === 'check') && sp.n >= next) { sp.finish(); sp.utter(60, 800); next = sp.n + 45000; }
  if (mode === 'run') { const on = PROMPTS.has($('prompt').textContent); if (on && !sp.speak && !sp.was) sp.utter(200, 700); if (!on && sp.speak) sp.finish(); sp.was = on; }
  return sp.room(h);
});
await import('../app/main.js'); const S = globalThis.bp; S.io.env = env;

test('audio does not start without headphones', () => { assert.equal($('start').disabled, true); $('phones').click(); assert.equal($('start').disabled, false); });
test('audio starts quietly and the level moves in small steps', async () => {
  $('start').click(); await until(() => !$('delay').disabled, 'start'); assert.match($('devinfo').textContent, /48000 Hz/); assert.equal($('gain').textContent, '-30 dB'); $('up').click(); assert.equal($('gain').textContent, '-28 dB');
});
test('the voice check sets the highest level, and the level stops there', async () => {
  const p = $('checkprompt'); $('check').click(); await until(() => /Now speak/.test(p.textContent), 'speak'); mode = 'check'; next = 0; await until(() => !S.busy, 'check'); mode = ''; sp.finish(); assert.ok(S.levels, $('checkout').textContent); assert.match($('checkout').textContent, /dB apart\. Highest useful level/); assert.ok(S.levels.snrDb > 30 && S.levels.gateDb < S.levels.speechDb - 14);
  const was = S.gain, top = S.levels.topGain; for (let i = 0; i < 40; i++) $('up').click(); assert.equal(S.gain, top); assert.match($('limited').textContent, /highest useful level/); while (S.gain > was) $('down').click(); assert.equal($('limited').textContent, ''); if ($('hearme').textContent === 'Stop') $('hearme').click(); await until(() => S.io.config.gateDb === S.levels.gateDb, 'gate');
});
test('delay test finds the known delay, and says so when there is no path', async () => {
  $('delay').click(); await until(() => /not found/.test($('delayout').textContent), 'no path'); assert.equal(S.delay, null);
  sp.leak = .3; $('delay').click(); await until(() => !S.busy && S.delay, 'delay'); assert.match($('tests').textContent, /Mouth to ear, formant shifts/); assert.ok(Math.abs(S.delay.gainDb - 20 * Math.log10(.3)) < 1, 'gain ' + S.delay.gainDb); assert.match($('heardout').textContent, /softer/); assert.ok(Math.abs(S.delay.medianMs - (22 + 128 / 48)) < .1, String(S.delay.medianMs));
  sp.leak = 0; $('leak').click(); await until(() => S.leak && !S.busy, 'leak'); assert.match($('tests').textContent, /None found/);
});
test('calibration sets the tracker for the speaker', async () => {
  const t = $('calprompt'); $('cal').click(); await until(() => /Stay silent/.test(t.textContent), 'silence'); await until(() => /Now speak/.test(t.textContent), 'speech'); mode = 'cal'; next = 0; await until(() => S.cal && !S.busy, 'calibration'); mode = ''; sp.speak = null;
  assert.ok(S.cal.ok, $('msg').textContent); assert.ok(Math.abs(S.cal.f1 / 580 - 1) < .05 && Math.abs(S.cal.f2 / 1800 - 1) < .05 && Math.abs(S.cal.f0 / 120 - 1) < .05);
});
test('a sustained design runs to the end and downloads', async () => {
  change($('preset'), 'F1 sustained'); change($('d_prompts'), 'bed; head'); for (const [k, v] of [['baseline', 3], ['hold', 4], ['washout', 2], ['probeEvery', 4], ['recordMs', 1200]]) change($('d_' + k), v); assert.match($('dsum').textContent, /11 trials/);
  w.document.querySelector('[data-step=run]').click(); mode = 'run'; assert.match($('ready').textContent, /participant code/); assert.ok($('go').disabled); $('who').value = '01'; w.document.querySelector('[data-step=run]').click(); assert.match($('ready').textContent, /^Check:\nAt this level.*may not be heard \(Setup\)\.$/); assert.match($('plan').textContent, /Participant 01.*11 trials/); $('go').click(); await until(() => $('prompt').textContent === 'Finished', 'session'); mode = '';
  const d = S.session.done; assert.equal(d.length, 11 + d.filter(t => t.attempt > 1).length); const probes = d.filter(t => t.def.condition === 'probe'); assert.equal(probes.length, 2);
  for (const t of d.filter(t => t.def.condition === 'shifted')) { assert.ok(t.voiceOnset > 0 && t.voiceOnset < .3, String(t.voiceOnset)); assert.ok(t.shiftOnset !== null); }
  w.document.querySelector('[data-step=data]').click(); await until(() => $('sessions').querySelector('button'), 'list'); $('sessions').querySelectorAll('button')[1].click(); await until(() => blobs.length, 'zip'); await until(() => !$('sessions').querySelectorAll('button')[2].disabled, 'ready'); $('sessions').querySelectorAll('button')[2].click(); await until(() => blobs.length > 1, 'zip without sound'); assert.match(blobs[1][0], /_no-sound\.zip$/); assert.ok(blobs[1][1].size < blobs[0][1].size / 3, `${blobs[1][1].size} ${blobs[0][1].size}`); fs.writeFileSync('/tmp/page-small.zip', Buffer.from(await blobs[1][1].arrayBuffer())); const [name, b] = blobs[0]; assert.match(name, /^sub-01_\d+T\d+\.zip$/);
  fs.writeFileSync('/tmp/page.zip', Buffer.from(await b.arrayBuffer())); assert.ok(b.size > 1e6);
});
test('a held vowel: wait for silence, the bar follows the voice, short holds are repeated, and noise goes on', async () => {
  change($('preset'), 'F1 within trials'); change($('d_prompts'), 'bed'); change($('d_blocks'), 1); change($('d_noise'), -20); assert.match($('dsum').textContent, /4 trials/); w.document.querySelector('[data-step=run]').click(); let n = 0, gap = 1, between = []; const long = sp.utter.bind(sp), f0 = S.io.onframe; S.io.onframe = (f, m) => { if (S.running && m.trial === null && S.session.done.length && !S.next) between.push(f[15]); f0(f, m); };
  sp.utter = (a, d) => long(a, n++ === 0 ? 500 : 2600); let bar = 0; const seen = setInterval(() => { bar = Math.max(bar, parseFloat($('bar').firstElementChild.style.width) || 0); }, 1); long(0, 1e6); sp.speak.v = 1; mode = 'hum'; $('go').click(); await until(() => /stop speaking/.test($('hint').textContent), 'asked to stop'); assert.equal(S.session.done.length, 0); sp.finish(); sp.was = false; mode = 'run';
  await until(() => $('prompt').textContent === 'Finished', 'session'); clearInterval(seen); mode = ''; sp.utter = long; S.io.onframe = f0; const d = S.session.done; assert.equal(d.length, 5); assert.equal(d[1].def.index, 1); assert.equal(d[1].attempt, 2); for (const t of d.slice(1)) { assert.ok(t.voiceOnset > .02, String(t.voiceOnset)); assert.ok(Math.abs(t.duration - t.voiceOnset - t.def.holdMs / 1000 - .25) < .05, `${t.duration} ${t.voiceOnset} ${t.def.holdMs}`); assert.ok(Number.isFinite(t.noiseDb)); } between.sort((a, b) => a - b); assert.ok(Math.abs(between[between.length >> 1] - d[1].noiseDb) < 2, `${between[between.length >> 1]} ${d[1].noiseDb}`);
});
test('the vowels of the speaker set the shifts', async () => {
  change($('preset'), 'F1 and F2 toward neighboring vowels'); w.document.querySelector('[data-step=run]').click(); assert.match($('ready').textContent, /Record the vowels/); assert.ok($('go').disabled); w.document.querySelector('[data-step=voice]').click(); assert.equal($('vowels').hidden, false); $('recvow').click(); await until(() => S.vowels && !S.busy, 'vowels'); assert.ok(S.vowels.ok, JSON.stringify(S.vowels));
  assert.ok(Math.abs(S.vowels.vowels.ae.f1 / 720 - 1) < .05 && Math.abs(S.vowels.vowels.ih.f2 / 2010 - 1) < .04, JSON.stringify(S.vowels)); assert.match($('vowtable').textContent, /% of the way/); w.document.querySelector('[data-step=run]').click(); assert.ok(!$('go').disabled, $('ready').textContent); change($('preset'), 'F1 sustained'); change($('d_prompts'), 'bed; head'); change($('d_recordMs'), 1200); w.document.querySelector('[data-step=run]').click();
});
test('trials without a voice are repeated once and the session pauses after four', async () => {
  $('go').click(); await until(() => /four recordings/.test($('msg').textContent), 'pause'); assert.equal(S.session.done.length, 4); assert.equal(S.session.done[1].attempt, 2); await until(() => S.next, 'waiting'); $('end').click(); $('end').click(); await until(() => $('prompt').textContent === 'Stopped', 'stop');
});
test('mute during a trial pauses the session, and the trial is repeated', async () => {
  mode = 'run'; $('go').click(); await until(() => S.running && S.io.wait && $('prompt').textContent, 'trial'); $('panic').click(); assert.match($('msg').textContent, /session is paused/); await until(() => S.next, 'paused'); assert.equal(S.session.done[0].muted, true); assert.equal($('go').textContent, 'Continue');
  $('go').click(); await until(() => S.session.done.length > 1, 'repeat'); assert.equal(S.muted, false); assert.equal(S.session.done[1].def.index, 1); assert.equal(S.session.done[1].attempt, 2); assert.equal(S.session.done[1].muted, false); $('end').click(); $('end').click(); await until(() => $('prompt').textContent === 'Stopped', 'stop'); mode = ''; sp.finish();
});
test('results of the session are shown in the page', async () => {
  w.document.querySelector('[data-step=data]').click(); await until(() => $('sessions').querySelector('button'), 'list'); const b = [...$('sessions').querySelectorAll('.sess')].find(d => !/: 4 rec/.test(d.textContent)) ?? $('sessions'); S.shown = b.textContent; b.querySelector('button').click(); await until(() => S.result, 'results'); await until(() => $('results').querySelector('svg') || /No response/.test($('results').textContent), 'chart'); fs.writeFileSync('/tmp/results.html', $('results').innerHTML);
});
test('mute silences every sound and a press restores it', async () => { let peak = 0; $('up').click(); assert.equal(S.hearing, true); $('panic').click(); assert.equal(S.muted, true); assert.equal(S.hearing, false); assert.match($('panic').textContent, /Unmute/); await new Promise(r => real(r, 100)); S.io.monitor({ mode: 'noise', noiseDb: -20 }); const f = S.io.onframe; S.io.onframe = (q, m) => { peak = Math.max(peak, ...m.output.map(Math.abs)); f(q, m); }; await new Promise(r => real(r, 200)); assert.equal(peak, 0); $('panic').click(); await new Promise(r => real(r, 200)); assert.ok(peak > .01, String(peak)); S.io.onframe = f; $('start').click(); await until(() => $('line').textContent === 'Audio is off', 'off'); real(() => process.exit(process.exitCode ?? 0), 300); });
