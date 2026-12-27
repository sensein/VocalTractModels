{
const FRAME = 1 / 30.00517, $ = id => document.getElementById(id), KEYS = SIGNALS.map(s => s.id), SIG = Object.fromEntries(SIGNALS.map(s => [s.id, s]));
const DEFAULT = ['spec', 'marks', 'F0', 'level', 'lip_gap_cm', 'lipfront', 'jaw_opening_cm', 'tongue_body_y_cm', 'tongue_body_x_cm', 'tongue_tip_y_cm', 'velum_port_cm', 'larynx_height_cm', 'ps', 'ct', 'oral', ...SIGNALS.filter(s => s.g === 'tongue' || s.g === 'face').map(s => s.id)];
const st = { C: 'inverse', mode: 'guide', view: [0, 1], t: 0, A: 'inverse', B: '', lines: true, showModel: true, rows: DEFAULT, soundNote: 'Loading the sound', ghost: null, pull: false };
let D, U, O, media, rows = [], playing = false, clock = null, audio = new Audio(), clipFor = null, lesson = 0, step = 0, seen = {}, dirty = true, userRows = [...DEFAULT], raf = 0;
audio.preservesPitch = audio.webkitPreservesPitch = true;
window.FPS = 30.00517;

const frameAt = t => { const k = Math.floor((t - st.u.lag) * FPS + 1e-3); return Math.max(st.u.frames[0], Math.min(st.u.frames[1], k)); };   // a frame is on screen until the next one
const nearest = t => { const k = Math.round((t - st.u.lag) * FPS); return Math.max(st.u.frames[0], Math.min(st.u.frames[1], k)); };
const timeOf = f => f / FPS + st.u.lag;
const say = (n, t) => { if (n.textContent !== t) n.textContent = t; };

(async () => {
  say($('loading'), 'Loading the traces');
  try { const [a, b] = await Promise.all(['data/film.json?v=ea19f82', 'data/outlines.json?v=ea19f82'].map(async u => (await fetch(u)).json())); D = a; U = Object.fromEntries(a.utterances.map(u => [u.id, u])); O = new Map(b.map(r => [r.f, r])); }
  catch (e) { say($('loading'), 'The data did not load. Reload the page to try again.'); return; }
  modelLessons(); build();
  media = new Media(D.meta.align, what => {
    if (what === 'progress') return say($('loading'), `Loading the film: ${(media.got / 1e6).toFixed(1)}${media.total ? ' of ' + (media.total / 1e6).toFixed(1) : ''} MB`);
    if (what === 'state') { say($('loading'), media.state === 'none' ? 'The film could not be loaded. The outline and all plots still work.' : media.state === 'nopicture' ? 'This browser cannot show the film. The outline and all plots still work.' : ''); if (media.state === 'none') st.soundNote = 'The sound could not be loaded.'; if (media.state === 'ready') cache(); }
    if (what === 'sound') { if (!media.sound) st.soundNote = 'This browser cannot read the film\'s sound.'; hear(); }
    dirty = true;
  });
  route(); addEventListener('hashchange', route); loop(); media.load();
})();

/* ---------- examples that need the model */
function modelLessons() {
  const at = (s, a, b) => { const v = s.v.filter((x, i) => x != null && s.t0 + i * s.dt >= a && s.t0 + i * s.dt <= b); return v.reduce((p, q) => p + q, 0) / v.length; }, has = k => D.utterances.some(u => u.model && u.model[k]);
  const L = id => GUIDE.find(g => g.id === id), p = L('pitch'), m = L('muscles');
  if (has('voice')) {
    const u = U.item4, v = u.model.voice, f = line(u.sound, 'F0'), c = line(v, 'ct'), q = line(v, 'ps'), n = x => Math.round(x), a = [8.02, 8.07], b = [8.30, 8.40];
    p.steps = [
      { t: 8.03, band: a, text: `The pitch is highest at the start of the stressed vowel, about ${n(at(f, ...a))} Hz, and falls to about ${n(at(f, ...b))} Hz by its last part. Two things can lower it: less air pressure from the lungs, or slacker vocal folds.` },
      { t: 8.2, band: [8.0, 8.4], text: `A model of the vocal folds was run backward to find the pressure and the muscle activity that give this pitch and loudness. Cricothyroid activity, which stretches the folds, falls from ${n(at(c, ...a))} to ${n(at(c, ...b))}%. Lung pressure falls from ${n(at(q, ...a))} to ${n(at(q, ...b))} cm H₂O.` },
      { t: 8.2, text: 'In the model, the muscle does most of the work. Cricothyroid activity alone reproduces about 95% of the pitch variation in a typical item, and lung pressure alone about a third.' }];
    p.note = 'These are estimates from the sound. Nobody measured the pressure or the muscle, and other muscles of the larynx were held constant.';
  }
  if (has('inverse')) {
    const A = (id, k, a, b) => Math.round(at({ ...line(U[id].model.inverse, 'act'), v: U[id].model.inverse.act[k] }, a, b)), i = [26.6, 26.75], o = [9.45, 9.62];
    m.steps = [
      { t: 26.7, band: i, text: `Orange lines on the film show the pull of four tongue muscles. A thicker line means more activity. In /i/, the rear part of the genioglossus draws the root of the tongue toward the chin (${A('item18', 'GGp', ...i)}%), and the body of the tongue bulges up and forward.` },
      { u: 'item5', t: 9.54, band: o, text: `In /ɑ/, the hyoglossus takes over (${A('item5', 'HG', ...o)}%, against ${A('item18', 'HG', ...i)}% in /i/) and pulls the tongue down and back, while the jaw openers lower the jaw. The rear genioglossus falls to ${A('item5', 'GGp', ...o)}%.` },
      { u: 'item5', t: 9.54, band: o, text: 'Recordings from tongue muscles in other speakers show both of these patterns. For the styloglossus and the front genioglossus they differ from the model, which uses both most in /ɑ/. Speakers used the first in high back vowels and the second in front vowels. To see every vowel and consonant side by side, open **Sounds** at the top.' }];
    m.note = 'These are estimates. They come from a simple model with a rigid tongue and are provisional. How strong the muscles are overall is not known.';
  }
}

/* ---------- controls */
function build() {
  const say_ = u => u.kind === 'item' ? `${u.name}   (${gloss(u.name)})` : u.name;
  $('item').append(...D.utterances.map((u, i) => new Option((u.kind === 'item' ? i + 1 + '.  ' : '') + say_(u), u.id)));
  GUIDE.forEach((g, i) => { if (!g.steps.length) return; const b = document.createElement('button'); b.setAttribute('role', 'tab'); b.textContent = g.name; b.dataset.i = i; b.onclick = () => { location.hash = 'guide-' + g.id; }; $('lessons').append(b); });
  for (const g of GROUPS) { const f = document.createElement('fieldset'), l = document.createElement('legend'); l.textContent = g.name; f.append(l); for (const s of SIGNALS.filter(s => s.g === g.id)) { const k = document.createElement('label'), c = document.createElement('input'); k.className = 'chk'; c.type = 'checkbox'; c.id = 's-' + s.id; c.checked = true; c.onchange = () => { userRows = KEYS.filter(q => $('s-' + q).checked); st.rows = userRows; layout(); }; k.append(c, s.name); f.append(k); } $('siglist').append(f); }
  $('symbols').querySelector('dl').append(...SYMBOLS.map(([a, b]) => { const d = document.createElement('div'), t = document.createElement('dt'), x = document.createElement('dd'); t.textContent = a; x.textContent = b; d.append(t, x); return d; }));
  for (const g of REFS) { const h = document.createElement('h4'), l = document.createElement('ul'); h.textContent = g.g; for (const r of g.r) { const li = document.createElement('li'), a = document.createElement('a'), s = document.createElement('span'); a.href = r.u; a.textContent = r.t; s.textContent = ' ' + r.w; li.append(`${r.a}${r.y ? ` (${r.y})` : ''}. `, a, `. ${r.v}.`, s); l.append(li); } $('refs').append(h, l); }
  say($('stamp'), `Data prepared ${new Date(D.meta.made + 'T12:00').toLocaleDateString('en-US', { year: 'numeric', month: 'long', day: 'numeric' })}.`);
  const on = (id, e, f) => $(id).addEventListener(e, f);
  on('play', 'click', toggle); on('fback', 'click', () => hop(-1)); on('fnext', 'click', () => hop(1)); on('rate', 'change', () => { audio.playbackRate = +$('rate').value; if (playing) start(); });
  on('item', 'change', () => { location.hash = 'explore-' + $('item').value; }); on('itemprev', 'click', () => other(-1)); on('itemnext', 'click', () => other(1));
  on('zin', 'click', () => zoom(.5)); on('zout', 'click', () => zoom(2)); on('zfit', 'click', () => look([st.u.t0, st.u.t1])); on('lines', 'change', () => { st.lines = $('lines').checked; dirty = true; });
  on('A', 'change', () => { st.A = $('A').value; models(); }); on('B', 'change', () => { st.B = $('B').value; models(); }); on('overlay', 'change', () => { st.showModel = $('overlay').checked; dirty = true; });
  for (const k of ['ofilm', 'ooutline', 'onames', 'opull']) on(k, 'change', () => { dirty = true; });
  on('C', 'change', () => { st.C = $('C').value; compare(); });
  PART.forEach(([n, c]) => { const s = document.createElement('span'), i = document.createElement('i'); i.style.background = c; s.append(i, n); $('partkey').append(s); });
  if (D.meta.jaw_weak != null) say($('jawnote'), `its outline was read once, from one clear frame, and is moved as one rigid piece with the jaw, which was tracked in every frame. It is not traced again in each frame. In ${D.meta.jaw_weak} of the ${D.meta.frames.toLocaleString('en-US')} frames on this page the tracking is less certain, and the line is dashed.`);
  on('hold', 'click', () => { st.ghost = st.ghost ? null : O.get(nearest(st.t)); holdLabel(); });
  on('prev', 'click', () => go(step - 1)); on('next', 'click', () => { const g = GUIDE[lesson]; if (step < g.steps.length - 1) go(step + 1); else { const n = GUIDE.findIndex((q, i) => i > lesson && q.steps.length); location.hash = n < 0 ? 'explore-' + st.u.id : 'guide-' + GUIDE[n].id; } });
  document.addEventListener('click', e => { if (!$('sigs').contains(e.target)) $('sigs').open = false; });
  document.addEventListener('keydown', e => {
    if (e.ctrlKey || e.metaKey || e.altKey || $('stage').hidden || /^(INPUT|SELECT|TEXTAREA)$/.test(e.target.tagName)) return; const k = e.key;
    if (k === ' ' && !/^(BUTTON|SUMMARY|A)$/.test(e.target.tagName)) toggle(); else if (k === 'ArrowLeft') e.shiftKey ? move(st.t - .005) : hop(-1); else if (k === 'ArrowRight') e.shiftKey ? move(st.t + .005) : hop(1); else if (k === '+' || k === '=') zoom(.5); else if (k === '-') zoom(2); else if (k === '0') look([st.u.t0, st.u.t1]); else if (k === '[' || k === ']') { if (st.mode === 'explore') other(k === '[' ? -1 : 1); else return; } else return; e.preventDefault();
  });
  const R = $('rows'), T = e => { const c = $('axis').firstElementChild.getBoundingClientRect(); return st.view[0] + (e.clientX - c.left) / c.width * (st.view[1] - st.view[0]); }; let drag = false;
  R.addEventListener('pointerdown', e => { if (e.target.tagName !== 'CANVAS' || e.button) return; drag = true; R.setPointerCapture(e.pointerId); stop(); move(T(e)); }); R.addEventListener('pointermove', e => { if (drag) move(T(e)); }); for (const n of ['pointerup', 'pointercancel']) R.addEventListener(n, () => { drag = false; });
  R.addEventListener('wheel', e => { const w = st.view[1] - st.view[0]; if (e.ctrlKey || e.metaKey) { e.preventDefault(); zoom(Math.exp(Math.max(-60, Math.min(60, e.deltaY)) / 120), T(e)); } else if (Math.abs(e.deltaX) > Math.abs(e.deltaY)) { e.preventDefault(); const d = e.deltaX / R.clientWidth * w; look([st.view[0] + d, st.view[1] + d]); } }, { passive: false });
  const redraw = () => { readInk(); dirty = true; }; new ResizeObserver(redraw).observe(document.body); new MutationObserver(redraw).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] }); matchMedia('(prefers-color-scheme:dark)').addEventListener('change', redraw); document.fonts?.ready.then(redraw); readInk();
}
const holdLabel = () => { say($('hold'), st.ghost ? 'Release the held outline' : 'Hold this outline'); dirty = true; };

/* ---------- where we are */
function route() {
  const [m, ...r] = (location.hash.slice(1) || 'guide').split('-'), rest = r.join('-'), mode = { explore: 'explore', about: 'about', sounds: 'sounds' }[m] || 'guide'; stop();
  document.querySelectorAll('nav a').forEach(a => a.getAttribute('href') === '#' + mode ? a.setAttribute('aria-current', 'page') : a.removeAttribute('aria-current')); $('about').hidden = mode !== 'about'; $('sounds').hidden = mode !== 'sounds'; $('stage').hidden = mode === 'about' || mode === 'sounds'; document.body.className = mode; st.mode = mode; if (mode === 'about') { scrollTo(0, 0); return; }
  if (mode === 'sounds') { scrollTo(0, 0); compare(); return; }
  if (mode === 'guide') { const i = Math.max(0, GUIDE.findIndex(g => g.id === rest && g.steps.length)); lesson = i; const g = GUIDE[i]; st.rows = g.rows; st.A = 'inverse'; st.B = ''; st.showModel = false; $('opull').checked = !!g.pull; $('onames').checked = i === 0; go(0, true); }
  else { st.band = st.ghost = null; holdLabel(); st.rows = userRows; st.showModel = $('overlay').checked; $('opull').checked = false; const [id, at] = rest.split('@'); select(U[id] ? id : st.u ? st.u.id : 'item1'); if (+at) move(+at); if (at) scrollTo(0, 0); }
}
function compare() { buildSounds(D, O, st, seen, (w, k) => { st.A = k; location.hash = `explore-${w.id}@${((w.a + w.b) / 2).toFixed(3)}`; }); }
function go(i, fresh) {
  const g = GUIDE[lesson], s = g.steps[step = Math.max(0, Math.min(g.steps.length - 1, i))]; stop(); document.querySelectorAll('#lessons button').forEach(b => { const on = +b.dataset.i === lesson; b.setAttribute('aria-selected', on); if (on && fresh) b.scrollIntoView({ block: 'nearest', inline: 'nearest' }); });
  const id = s.u || g.u; if (!st.u || st.u.id !== id || fresh) select(id); const u = st.u; st.view = [...(s.view || (id === g.u && g.view) || [u.t0, u.t1])]; st.band = s.band || null; st.ghost = s.ghost ? O.get(Math.round((s.ghost[1] - U[s.ghost[0]].lag) * FPS)) : null; holdLabel();
  say($('ltitle'), g.name); $('ltext').replaceChildren(...s.text.split('**').map((q, k) => { if (k % 2) { const b = document.createElement('b'); b.textContent = q; return b; } return q; })); say($('lnote'), g.note || ''); $('lnote').hidden = !g.note; say($('lcount'), `${step + 1} of ${g.steps.length}`); $('prev').disabled = !step; say($('next'), step < g.steps.length - 1 ? 'Next' : GUIDE.some((q, k) => k > lesson && q.steps.length) ? 'Next example' : 'Open the explorer'); move(s.t);
}
function select(id) {
  st.u = U[id]; st.view = [st.u.t0, st.u.t1]; st.spec = null; $('item').value = id; const m = st.u.model || {}, keys = Object.keys(MODELS).filter(k => m[k]);
  $('A').replaceChildren(...(keys.length ? keys.map(k => new Option(MODELS[k].name, k)) : [new Option('No model for this item', '')])); $('B').replaceChildren(new Option('Nothing', ''), ...keys.map(k => new Option(MODELS[k].name, k))); if (!m[st.A]) st.A = m.inverse ? 'inverse' : keys[0] || ''; if (!m[st.B]) st.B = ''; $('A').value = st.A; $('B').value = st.B; $('A').disabled = $('B').disabled = !keys.length;
  const p = st.u.phones.find(p => 'iɪɛæɑʊuɔa'.includes(p.p[0]) && p.b > p.a + .1) || st.u.phones[0]; st.t = (p.a + p.b) / 2; if (st.u.kind === 'item') { const q = st.u.phones.filter(p => 'iɪɛæɑʊu'.includes(p.p[0])).pop(); if (q) st.t = (q.a + q.b) / 2; }
  models(true); hear(); cache();
}
function models(quiet) { const u = st.u, a = MODELS[st.A], b = MODELS[st.B]; say($('modeltext'), a ? a.text + ' ' + a.lack + (b ? ' Dashed: ' + b.name + '. ' + b.text : '') : 'The model was fitted to 26 of the 31 items and to both sentences, but not to this item.'); $('pullbox').hidden = !(u.model && u.model[st.A] && u.model[st.A].act); layout(); }
function other(d) { const L = D.utterances, i = L.indexOf(st.u); location.hash = 'explore-' + L[(i + d + L.length) % L.length].id; }
function cache() { if (media && media.state === 'ready' && st.u) { const u = st.u; media.hold = null; media.want(u.frames[0], u.frames[1], () => frameAt(st.t)); } }
function hear() { if (!media || !media.sound || !st.u) return; const u = st.u; if (clipFor !== u) { if (audio.src) URL.revokeObjectURL(audio.src); audio.src = media.clip(u.t0, u.t1 + .05); clipFor = u; } st.spec = media.spectrogram(u.t0, u.t1); dirty = true; }

/* ---------- rows */
function layout() {
  const L = $('list'), m = st.u.model || {}; rows = []; const out = [];
  /* All muscles of an utterance share one scale, so a large hill means a strong muscle and rest looks like rest. */
  const peak = Math.max(40, ...[st.A, st.B].flatMap(k => Object.entries(m[k]?.act || {}).filter(([n]) => SIG[n]).map(([, v]) => Math.max(...v)))), full = Math.min(100, Math.ceil(peak / 10) * 10); for (const s of SIGNALS) if (s.solid) s.hi = full;
  for (const g of GROUPS) {
    const S = SIGNALS.filter(s => s.g === g.id && st.rows.includes(s.id)); if (!S.length) continue;
    const have = S.filter(s => !s.own || [m[st.A], m[st.B]].some(q => q && s.model(q)) || (g.id === 'voice' && (s.id === 'oral' ? m.whole : m.voice)));
    if (st.mode === 'explore' || g.src === 'model') { const h = document.createElement('div'); h.className = 'group'; h.textContent = g.name; if (g.src === 'model') { const q = document.createElement('span'); q.textContent = '   estimated, not recorded. Model: ' + (g.id === 'voice' ? 'vocal folds fitted to the sound' : [st.A, st.B].filter(k => k && m[k]?.act).map(k => MODELS[k].name).join(' and ') || 'none') + (g.id !== 'voice' && have.length && have.some(s => s.solid) ? `. Full height: ${full}% of the largest force` : ''); h.append(q); } out.push(h); }
    if (!have.length) { const n = document.createElement('p'); n.className = 'none'; n.textContent = !D.meta.model_files.length ? 'No model output in this data file yet.' : !Object.keys(m).length ? 'The model was not fitted to this item.' : g.id === 'face' ? 'Lip muscles are part of the model "' + MODELS.diva_muscle.name + '" only' + (m.diva_muscle ? '. Choose it above to see them.' : ', which has not been run on this utterance.') : 'This model commands positions, so it has no muscle activity.'; out.push(n); continue; }
    const strip = st.mode === 'explore' && g.src === 'model' && g.id !== 'voice' ? [{ ...SIG.marks, h: 24, plain: 1 }] : [];
    for (const s of [...strip, ...have]) {
      const r = document.createElement('div'), b = document.createElement('button'), i = document.createElement('i'), v = document.createElement('b'), c = document.createElement('canvas'), w = document.createElement('div'); r.className = 'row c-' + s.src; b.className = 'lab'; i.textContent = s.plain ? 'Sounds' : s.name; b.append(i, v); const h = Math.round(s.h * (st.mode === 'guide' && s.kind !== 'marks' ? 1.35 : 1)); c.style.height = h + 'px'; c.setAttribute('role', 'img'); c.setAttribute('aria-label', s.name + ' over time');
      w.className = 'why'; for (const t of [s.text, s.how]) { const p = document.createElement('p'); p.textContent = t; w.append(p); } w.hidden = !seen[s.id]; b.setAttribute('aria-expanded', !w.hidden); b.onclick = () => { w.hidden = !w.hidden; seen[s.id] = !w.hidden; b.setAttribute('aria-expanded', !w.hidden); };
      r.append(b, c, w); out.push(r); rows.push({ sig: s, cv: c, val: v, h });
    }
  }
  if (st.mode === 'explore' && m[st.A] && st.rows.some(k => SIG[k].g === 'tongue' || SIG[k].g === 'face')) { const h = document.createElement('div'), n = document.createElement('p'); h.className = 'group'; h.textContent = 'Parts without muscles'; n.className = 'none'; n.textContent = MODELS[st.A].lack; out.push(h, n); }
  L.replaceChildren(...out); dirty = true;
}

/* ---------- time */
function move(t) { st.t = Math.max(st.view[0], Math.min(st.view[1], t)); dirty = true; }
function hop(d) { stop(); const f = nearest(st.t) + d, t = timeOf(f) + 1e-4; if (f < st.u.frames[0] || f > st.u.frames[1]) return; if (t < st.view[0] || t > st.view[1]) { const w = st.view[1] - st.view[0]; look([t - w / 2, t + w / 2]); } move(t); }
function look(v) { const u = st.u, w = Math.min(Math.max(v[1] - v[0], .06), u.t1 - u.t0), a = Math.max(u.t0, Math.min(u.t1 - w, v[0])); st.view = [a, a + w]; move(st.t); }
function zoom(k, at) { const c = at ?? st.t, [a, b] = st.view; look([c - (c - a) * k, c - (c - a) * k + (b - a) * k]); }
function toggle() { playing ? stop() : start(); }
function start() {
  if (st.t > st.view[1] - .03 || st.band && !playing && st.mode === 'guide') st.t = st.view[0]; playing = true; say($('play'), 'Pause'); $('play').setAttribute('aria-label', 'Pause'); const r = +$('rate').value; clock = { t: st.t, w: performance.now(), r };
  if (media && media.sound && clipFor === st.u) { audio.playbackRate = r; audio.currentTime = st.t - st.u.t0; audio.play().catch(() => {}); }
}
function stop() { if (!playing) return; playing = false; audio.pause(); say($('play'), 'Play'); $('play').setAttribute('aria-label', 'Play'); }
function tickTime() {
  const on = media && media.sound && !audio.paused && !audio.ended; let t = clock.t + (performance.now() - clock.w) / 1000 * clock.r;
  if (on) { const s = st.u.t0 + audio.currentTime; if (Math.abs(s - t) > .025) { clock = { t: s, w: performance.now(), r: clock.r }; t = s; } else clock.t += (s - t) * .1; }
  if (t >= st.view[1]) { if ($('loop').checked) { st.t = st.view[0]; start(); return; } st.t = st.view[1]; stop(); } else st.t = t; dirty = true;
}

/* ---------- drawing */
let drawn = '';
function loop() {
  raf = requestAnimationFrame(loop); if (playing) tickTime(); if (!dirty || st.mode === 'about' || st.mode === 'sounds' || !st.u) return; dirty = false;
  const u = st.u, f = frameAt(st.t), W = document.documentElement.clientWidth, key = [u.id, st.view, st.band, st.A, st.B, st.lines, st.showModel, st.rows.length, !!st.spec, st.soundNote, W, INK.bg, rows.length, st.mode].join('|');
  if (key !== drawn || rows.some(r => !r.done)) { rows.forEach(r => { drawRow(r, st); r.done = true; }); axis(); drawn = key; } else for (const m of rows) if (m.sig.kind === 'marks') drawRow(m, st);
  const c = $('axis').firstElementChild, x = c.offsetLeft + (st.t - st.view[0]) / (st.view[1] - st.view[0]) * c.clientWidth; $('cursor').style.transform = `translateX(${x}px)`;
  for (const r of rows) { const s = r.sig; let q = ''; if (s.id === 'spec') { const v = ['F1', 'F2', 'F3'].map(k => valueAt(line(u.sound, k), st.t)); q = v[0] ? `F1 ${v[0]}, F2 ${v[1]} Hz` : 'no formants here'; } else if (s.kind === 'marks') { const p = u.phones.find(p => st.t >= p.a && st.t < p.b); q = p ? (p.p.endsWith('+') ? 'burst of /' + p.p[0] + '/' : '/' + p.p + '/') : 'silence'; } else { const a = (r.series || []).map(z => valueAt(z, st.t)), b = (r.model || []).map(z => z ? valueAt(z, st.t) : null), n = v => v == null ? '–' : v.toFixed(s.d); q = a.length ? `${a.map(n).join(' / ')} ${s.unit}` : ''; if (s.own) q = `${n(b[0])}${b[1] != null ? ' / ' + n(b[1]) : ''}${s.unit === '%' ? '' : ' '}${s.unit}`; else if (st.showModel && b[0] != null) q += `, model ${n(b[0])}`; } say(r.val, q); }
  const rec = O.get(f), A = u.model && u.model[st.A], g = k => A && valueAt({ t0: A.t0, dt: A.dt, v: k }, st.t), pull = $('opull').checked && A && A.act && g(A.move.jaw_opening_cm) != null ? { jaw: g(A.move.jaw_opening_cm), x: g(A.move.tongue_body_x_cm), y: g(A.move.tongue_body_y_cm), act: { GGp: g(A.act.GGp), GGa: g(A.act.GGa), SG: g(A.act.SG), HG: g(A.act.HG) } } : null, img = media && media.get(f); if (media && media.state === 'ready' && !img) media.first = f;
  drawFilm($('film'), { img, rec, ghost: st.ghost, film: $('ofilm').checked, outline: $('ooutline').checked, names: $('onames').checked, pull });
  say($('where'), `${(st.t - u.t0).toFixed(3)} s   ·   film frame ${f}   ·   sound track at ${st.t.toFixed(3)} s` + (media && media.state === 'ready' && !img && $('ofilm').checked ? '   ·   loading this frame' : '')); $('rows').setAttribute('aria-valuemax', (u.t1 - u.t0).toFixed(2)); $('rows').setAttribute('aria-valuenow', (st.t - u.t0).toFixed(3)); $('rows').setAttribute('aria-valuetext', `${(st.t - u.t0).toFixed(3)} seconds, film frame ${f}`);
}
function axis() { const c = $('axis').firstElementChild, [g, W] = paint(c, 20), [a, b] = st.view, u = st.u, n = [.01, .02, .05, .1, .2, .5, 1].find(s => W * s / (b - a) > 46) || 1; g.fillStyle = INK.soft; g.strokeStyle = INK.soft; g.font = '12px "Source Sans 3", system-ui, sans-serif'; g.textAlign = 'center'; g.textBaseline = 'top'; for (let t = Math.ceil((a - u.t0) / n - 1e-6) * n; t <= b - u.t0 + 1e-6; t += n) { const x = (t + u.t0 - a) / (b - a) * W; g.fillRect(x - .5, 15, 1, 5); g.fillText(t.toFixed(n < .1 ? 2 : 1) + (t < n / 2 ? ' s' : ''), Math.max(12, Math.min(W - 12, x)), 0); } }
window.viewer = { st, get media() { return media; }, frameAt, get audio() { return audio; }, get playing() { return playing; } };
}
