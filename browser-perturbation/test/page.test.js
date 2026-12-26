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
  if (mode === 'cal' && sp.n >= next) { sp.finish(); sp.utter(60, 800); next = sp.n + 45000; }
  if (mode === 'run') { const on = PROMPTS.has($('prompt').textContent); if (on && !sp.speak && !sp.was) sp.utter(200, 700); if (!on && sp.speak) sp.finish(); sp.was = on; }
  return sp.room(h);
});
await import('../app/main.js'); const S = globalThis.bp; S.io.env = env;

test('audio does not start without headphones', () => { assert.equal($('start').disabled, true); $('phones').click(); assert.equal($('start').disabled, false); });
test('audio starts quietly and the level moves in small steps', async () => {
  $('start').click(); await until(() => !$('delay').disabled, 'start'); assert.match($('devinfo').textContent, /48000 Hz/); assert.equal($('gain').textContent, '-30 dB'); $('up').click(); assert.equal($('gain').textContent, '-28 dB');
});
test('delay test finds the known delay, and says so when there is no path', async () => {
  $('delay').click(); await until(() => /not found/.test($('delayout').textContent), 'no path'); assert.equal(S.delay, null);
  sp.leak = .3; $('delay').click(); await until(() => /round trip/.test($('delayout').textContent), 'delay'); assert.ok(Math.abs(S.delay.medianMs - (22 + 128 / 48)) < .1, String(S.delay.medianMs));
  sp.leak = 0; $('leak').click(); await until(() => /No leakage/.test($('delayout').textContent), 'leak');
});
test('calibration sets the tracker for the speaker', async () => {
  const t = $('calprompt'); $('cal').click(); await until(() => /Stay silent/.test(t.textContent), 'silence'); await until(() => /Now say/.test(t.textContent), 'speech'); mode = 'cal'; next = 0; await until(() => S.cal && !S.busy, 'calibration'); mode = ''; sp.speak = null;
  assert.ok(S.cal.ok, $('msg').textContent); assert.ok(Math.abs(S.cal.f1 / 580 - 1) < .05 && Math.abs(S.cal.f2 / 1800 - 1) < .05 && Math.abs(S.cal.f0 / 120 - 1) < .05);
});
test('a sustained design runs to the end and downloads', async () => {
  change($('preset'), 'F1 sustained'); change($('d_prompts'), 'bed; head'); for (const [k, v] of [['baseline', 3], ['hold', 4], ['washout', 2], ['probeEvery', 4], ['recordMs', 1200]]) change($('d_' + k), v); assert.match($('dsum').textContent, /11 trials/);
  w.document.querySelector('[data-step=run]').click(); mode = 'run'; assert.equal($('ready').textContent, ''); $('go').click(); await until(() => $('prompt').textContent === 'Finished', 'session'); mode = '';
  const d = S.session.done; assert.equal(d.length, 11 + d.filter(t => t.attempt > 1).length); const probes = d.filter(t => t.def.condition === 'probe'); assert.equal(probes.length, 2);
  for (const t of d.filter(t => t.def.condition === 'shifted')) { assert.ok(t.voiceOnset > 0 && t.voiceOnset < .3, String(t.voiceOnset)); assert.ok(t.shiftOnset !== null); }
  w.document.querySelector('[data-step=data]').click(); await until(() => $('sessions').querySelector('button'), 'list'); $('sessions').querySelector('button').click(); await until(() => blobs.length, 'zip'); const [name, b] = blobs[0]; assert.match(name, /^sub-01_\d+T\d+\.zip$/);
  fs.writeFileSync('/tmp/page.zip', Buffer.from(await b.arrayBuffer())); assert.ok(b.size > 1e6);
});
test('trials without a voice are repeated once and the session pauses after four', async () => {
  $('go').click(); await until(() => /four recordings/.test($('msg').textContent), 'pause'); assert.equal(S.session.done.length, 4); assert.equal(S.session.done[1].attempt, 2); await until(() => S.next, 'waiting'); $('end').click(); await until(() => $('prompt').textContent === 'Stopped', 'stop');
});
test('mute silences the output', async () => { $('panic').click(); assert.equal($('gain').textContent, '-60 dB'); $('start').click(); await until(() => $('line').textContent === 'Audio is off', 'off'); real(() => process.exit(process.exitCode ?? 0), 300); });
