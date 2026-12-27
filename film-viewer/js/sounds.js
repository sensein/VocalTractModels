/* Muscles by sound: for each vowel and consonant, the traced shapes at that moment and the mean activity of every muscle. */
const SOUNDS = { vowel: [...'iɪɛæɑʊu'], consonant: [...'ptkdnsz'] };
const SVG = 'http://www.w3.org/2000/svg';

function buildSounds(D, O, st, seen, open) {
  const box = document.getElementById('compare'), W = D.meta.sounds || [], el = (t, c, x) => { const n = document.createElement(t); if (c) n.className = c; if (x != null) n.textContent = x; return n; }, U = Object.fromEntries(D.utterances.map(u => [u.id, u]));
  const model = MODELS[st.C] && W.some(w => U[w.id].model?.[st.C]?.act) ? st.C : 'inverse', M = SIGNALS.filter(s => (s.g === 'tongue' || s.g === 'face') && W.some(w => U[w.id].model?.[model]?.act?.[s.id]));
  const mean = (w, k) => { const m = U[w.id].model?.[model], v = m && m.act && m.act[k]; if (!v) return null; let n = 0, q = 0; for (let i = Math.round((w.a - m.t0) / m.dt); i < Math.round((w.b - m.t0) / m.dt); i++) if (v[i] != null) { q += v[i]; n++; } return n ? q / n : null; };
  const val = {}; for (const m of M) for (const k in SOUNDS) for (const s of SOUNDS[k]) { const L = W.filter(w => w.kind === k && w.s === s).map(w => [w, mean(w, m.id)]).filter(q => q[1] != null); if (L.length) val[m.id + k + s] = { L, v: L.reduce((a, q) => a + q[1], 0) / L.length }; }
  const top = m => Math.max(20, Math.ceil(Math.max(...Object.keys(val).filter(k => k.startsWith(m)).flatMap(k => val[k].L.map(q => q[1]))) / 10) * 10);
  const out = [];
  for (const k in SOUNDS) {
    const S = SOUNDS[k].filter(s => W.some(w => w.kind === k && w.s === s)), sec = el('section'), t = el('div', 'cmp'); sec.append(el('h3', '', k === 'vowel' ? 'Vowels' : 'Consonants'), t); t.setAttribute('role', 'table'); t.setAttribute('aria-label', 'Muscle activity by ' + k + ', ' + MODELS[model].name); t.style.setProperty('--n', S.length);
    const row = c => { const r = el('div', c); r.setAttribute('role', 'row'); t.append(r); return r; }, cell = (r, c, role) => { const n = el('div', c); n.setAttribute('role', role); r.append(n); return n; };
    const h = row('hd'); cell(h, 'lab', 'columnheader').textContent = 'Traced shape';
    for (const s of S) {
      const L = W.filter(w => w.kind === k && w.s === s), c = cell(h, '', 'columnheader'), b = el('button', 'shape'), w0 = L[0]; b.append(el('b', '', '/' + s + '/'), shape(L, O), el('span', '', L.length === 1 ? '1 item' : L.length + ' items')); b.title = 'Items: ' + L.map(w => U[w.id].name).join(', '); b.setAttribute('aria-label', `/${s}/, ${L.length} items. Open ${U[w0.id].name} in the explorer at this moment`); b.onclick = () => open(w0, model); c.append(b);
    }
    let g = '';
    for (const m of M) {
      if (m.g !== g) { g = m.g; const q = row('gp'), c = cell(q, 'gp-t', 'rowheader'); c.append(GROUPS.find(x => x.id === g).name); c.append(el('span', '', '   ' + MODELS[model].name + ', estimated')); }
      const r = row('ms'), n = cell(r, 'lab', 'rowheader'), b = el('button', '', m.name), hi = top(m.id), best = Math.max(...S.map(s => val[m.id + k + s]?.v ?? -1)); n.append(b, el('span', '', `full height ${hi}%`)); const why = el('div', 'why'); for (const x of [m.text, m.how.replace(' The scale differs between muscles; its top is printed at the right.', '')]) why.append(el('p', '', x)); why.hidden = true; n.append(why); b.setAttribute('aria-expanded', 'false'); b.onclick = () => { const on = why.hidden; closeWhy(); why.hidden = !on; b.setAttribute('aria-expanded', on); };
      for (const s of S) {
        const q = val[m.id + k + s], c = cell(r, 'v', 'cell'); if (!q) { c.textContent = '–'; continue; }
        const f = el('div', 'fill'), i = el('i'), lo = Math.min(...q.L.map(x => x[1])), up = Math.max(...q.L.map(x => x[1])); i.style.height = 100 * q.v / hi + '%'; f.append(i); if (q.L.length > 1) { const e = el('u'); e.style.bottom = 100 * lo / hi + '%'; e.style.height = 100 * (up - lo) / hi + '%'; f.append(e); }
        const x = el(q.v === best ? 'b' : 'span', 'num', Math.round(q.v) + '%'); c.title = `${m.name} in /${s}/: ${q.v.toFixed(1)}%` + (q.L.length > 1 ? `, items from ${lo.toFixed(1)} to ${up.toFixed(1)}%` : ` (${U[q.L[0][0].id].name})`); c.append(f, x);
      }
    }
    out.push(sec);
  }
  box.replaceChildren(...out);
  const sel = document.getElementById('C'); if (!sel.options.length) sel.append(...Object.keys(MODELS).filter(k => W.some(w => U[w.id].model?.[k]?.act)).map(k => new Option(MODELS[k].name, k))); sel.value = model; document.getElementById('ctext').textContent = MODELS[model].text + ' ' + MODELS[model].lack;
}

const closeWhy = () => document.querySelectorAll('#compare .why:not([hidden])').forEach(w => { w.hidden = true; w.parentNode.querySelector('button').setAttribute('aria-expanded', 'false'); });
document.addEventListener('click', e => { if (!e.target.closest('#compare .lab')) closeWhy(); });
document.addEventListener('keydown', e => { if (e.key === 'Escape') closeWhy(); });

/* Outlines of all items with this sound, laid over each other in the frame of the upper jaw. */
function shape(L, O) {
  const v = document.createElementNS(SVG, 'svg'); v.setAttribute('viewBox', '-4.95 -3.95 11 8.1'); v.setAttribute('aria-hidden', 'true'); const a = Math.max(.35, 1 / Math.sqrt(L.length));
  L.forEach((w, n) => {
    const r = O.get(w.f); if (!r) return; const [th, ox, oy] = r.h, c = Math.cos(th), s = Math.sin(th);
    for (const l of r.L) {
      const k = l[0]; if (![0, 1, 3, 4, 8].includes(k) || (k === 3 || k === 4) && n) continue; let d = ''; for (let i = 2; i < l.length; i += 2) { const x = l[i] / 10 - ox, y = l[i + 1] / 10 - oy; d += (d ? 'L' : 'M') + ((c * x + s * y) / 28).toFixed(2) + ' ' + ((-s * x + c * y) / 28).toFixed(2); }
      const p = document.createElementNS(SVG, 'path'); p.setAttribute('d', d); p.setAttribute('class', 'o' + k); if (k !== 3 && k !== 4) p.style.opacity = k === 0 ? a : a * .8; v.append(p);
    }
  });
  return v;
}
