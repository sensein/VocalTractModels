/* Loads the film once and gives the page single frames, the sound of one utterance, and its spectrogram.
   The film is not part of this repository. The page looks for a copy beside it and then for the public dataset. */
const FILM_AT = ['media/film.mp4', 'https://huggingface.co/datasets/satrajit/ken-stevens-xray-film/resolve/main/KNS_X-ray_Film.mp4'];
const RATE = 22050, NFFT = 512, HOP = .001, TOPHZ = 5000;

class Media {
  constructor(align, onchange) { this.align = align; this.onchange = onchange; this.frames = new Map(); this.job = 0; this.state = 'loading'; this.got = 0; this.sound = null; this.shift = 0; }

  async load() {
    let buf = null;
    for (const url of FILM_AT) {
      try {
        const r = await fetch(url); if (!r.ok || /html/.test(r.headers.get('content-type') || '')) continue;
        const n = +r.headers.get('content-length') || 0, rd = r.body.getReader(), parts = [];
        for (;;) { const { done, value } = await rd.read(); if (done) break; parts.push(value); this.got += value.length; this.total = n; this.onchange('progress'); }
        buf = await new Blob(parts, { type: 'video/mp4' }).arrayBuffer(); this.from = url; break;
      } catch (e) { this.got = 0; }
    }
    if (!buf) { this.state = 'none'; this.onchange('state'); return; }
    this.state = 'ready';
    const v = this.video = document.createElement('video'); v.muted = true; v.playsInline = true; v.preload = 'auto'; v.src = URL.createObjectURL(new Blob([buf], { type: 'video/mp4' }));
    this.seekable = new Promise(ok => { v.addEventListener('loadeddata', () => ok(true), { once: true }); v.addEventListener('error', () => ok(false), { once: true }); }); v.load();
    this.seekable.then(ok => { if (!ok) this.state = 'nopicture'; this.onchange('state'); });
    try {
      const c = new (window.OfflineAudioContext || window.webkitOfflineAudioContext)(1, 1, RATE), a = await c.decodeAudioData(buf.slice(0)), l = a.getChannelData(0), r = a.numberOfChannels > 1 ? a.getChannelData(1) : l, y = new Float32Array(l.length); let top = 0;
      for (let i = 0; i < y.length; i++) y[i] = (l[i] + r[i]) / 2;
      for (let i = RATE * 3 | 0; i < RATE * 56 && i < y.length; i++) top = Math.max(top, Math.abs(y[i]));
      this.sound = y; this.gain = .9 / (top || 1); this.shift = this.findShift(y);
    } catch (e) { this.sound = null; }
    this.onchange('sound');
  }

  /* Browsers differ by up to 50 ms in how they cut the start of compressed sound. The level curve in the data file, on the
     clock of the annotations, tells where this browser's copy starts. Returns seconds to add to a time before reading a sample. */
  findShift(y) {
    const { dt, db } = this.align, w = Math.round(.01 * RATE), n = db.length, cum = new Float64Array(y.length + 1);
    for (let i = 0; i < y.length; i++) cum[i + 1] = cum[i] + y[i] * y[i];
    const at = t => { const c = Math.round(t * RATE), a = Math.max(0, c - (w >> 1)), b = Math.min(y.length, c + (w >> 1)); return b > a ? 10 * Math.log10((cum[b] - cum[a]) / (b - a) + 1e-12) : -120; };
    let top = -200; for (let i = 700; i < n; i++) top = Math.max(top, at(i * dt));
    const cost = s => { let e = 0; for (let i = 700; i < n - 200; i += 2) e += Math.abs(Math.max(at(i * dt + s) - top, -60) - db[i]); return e; };
    let best = 0, bc = 1e99; for (let s = -.08; s <= .0801; s += .004) { const c = cost(s); if (c < bc) { bc = c; best = s; } }
    const mid = best; for (let s = mid - .004; s <= mid + .0041; s += .0005) { const c = cost(s); if (c < bc) { bc = c; best = s; } }
    return Math.abs(best) < .003 ? 0 : best;                    // smaller values are the noise of this estimate
  }

  /* Frames of one utterance are read by seeking and kept, so scrubbing and slow playback always show the exact frame. */
  async want(lo, hi, now) {
    const id = ++this.job; if (!this.video || !await this.seekable) return;
    for (const k of [...this.frames.keys()]) if ((k < lo - 5 || k > hi + 5) && !this.hold?.has(k)) { this.frames.get(k).close?.(); this.frames.delete(k); }
    while (id === this.job) {
      let k = this.first; if (k == null || this.frames.has(k)) { k = null; const c = now(); for (let d = 0; d <= hi - lo && k === null; d++) for (const q of [c + d, c - d]) if (q >= lo && q <= hi && !this.frames.has(q)) { k = q; break; } }
      this.first = null; if (k === null) return;
      const im = await this.grab(k); if (!im) return; this.frames.set(k, im); this.onchange('frame');
    }
  }
  grab(k) {
    const run = () => new Promise(ok => {
      const v = this.video, done = async () => { clearTimeout(t); v.removeEventListener('seeked', done); try { ok(await createImageBitmap(v)); } catch (e) { ok(null); } }, t = setTimeout(done, 3000);
      v.addEventListener('seeked', done); v.currentTime = (k + .5) / 30;
    });
    return this.queue = (this.queue || Promise.resolve()).then(run);
  }
  get(k) { return this.frames.get(k) || null; }

  /* The sound of [a, b] as a small WAV file, for an audio element that can play slowly at the same pitch. */
  clip(a, b) {
    if (!this.sound) return null;
    const i0 = Math.round((a + this.shift) * RATE), n = Math.round((b - a) * RATE), d = new DataView(new ArrayBuffer(44 + 2 * n)), s = (o, t) => [...t].forEach((c, i) => d.setUint8(o + i, c.charCodeAt(0)));
    s(0, 'RIFF'); d.setUint32(4, 36 + 2 * n, true); s(8, 'WAVEfmt '); d.setUint32(16, 16, true); d.setUint16(20, 1, true); d.setUint16(22, 1, true); d.setUint32(24, RATE, true); d.setUint32(28, 2 * RATE, true); d.setUint16(32, 2, true); d.setUint16(34, 16, true); s(36, 'data'); d.setUint32(40, 2 * n, true);
    for (let i = 0; i < n; i++) d.setInt16(44 + 2 * i, Math.max(-1, Math.min(1, (this.sound[i0 + i] || 0) * this.gain)) * 32767, true);
    return URL.createObjectURL(new Blob([d], { type: 'audio/wav' }));
  }

  spectrogram(a, b) {
    if (!this.sound) return null;
    const W = Math.round((b - a) / HOP), H = Math.round(TOPHZ / RATE * NFFT), L = 132, D = new Float32Array(W * H), re = new Float32Array(NFFT), im = new Float32Array(NFFT), y = this.sound; let top = -999;
    for (let x = 0; x < W; x++) {
      const c = Math.round((a + this.shift + x * HOP) * RATE) - (L >> 1); re.fill(0); im.fill(0);
      for (let i = 0; i < L; i++) re[i] = ((y[c + i] || 0) - .9 * (y[c + i - 1] || 0)) * (.5 - .5 * Math.cos(2 * Math.PI * (i + .5) / L));
      fft(re, im); for (let k = 0; k < H; k++) { const v = 10 * Math.log10(re[k] * re[k] + im[k] * im[k] + 1e-12); D[k * W + x] = v; }
    }
    const s = Float32Array.from(D).sort(); top = s[Math.floor(s.length * .997)];
    const p = new Uint8Array(W * H); for (let i = 0; i < p.length; i++) p[i] = 255 * Math.max(0, Math.min(1, (D[i] - top + 50) / 50));
    return { W, H, p };
  }
}
function fft(re, im) {
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) { let b = n >> 1; for (; j & b; b >>= 1) j ^= b; j ^= b; if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; } }
  for (let l = 2; l <= n; l <<= 1) { const g = -2 * Math.PI / l, h = l >> 1; for (let k = 0; k < h; k++) { const c = Math.cos(g * k), s = Math.sin(g * k); for (let i = k; i < n; i += l) { const q = i + h, tr = re[q] * c - im[q] * s, ti = re[q] * s + im[q] * c; re[q] = re[i] - tr; im[q] = im[i] - ti; re[i] += tr; im[i] += ti; } } }
}
