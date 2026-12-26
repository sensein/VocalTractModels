/* Speech level at the microphone, relative to full scale and to this speaker's
 * own recording in Voice. It is not a sound pressure level. */
const LO = -80, SPAN = 80, pos = v => Math.max(0, Math.min(100, (v - LO) / SPAN * 100));
export class Meter {
  constructor(els) {
    this.els = els.map(e => { e.innerHTML = '<div class="scale" aria-hidden="true"><b class="good"></b><i class="level"></i><i class="peak"></i></div><div class="zones" aria-hidden="true"><span>Soft</span><span>Good</span><span>Loud</span></div><p class="state"></p><p class="note">Speech level at the microphone, dB full scale. Not calibrated in sound pressure.</p>'; return { box: e, good: e.querySelector('.good'), level: e.querySelector('.level'), peak: e.querySelector('.peak'), text: e.querySelector('.state'), names: e.querySelectorAll('.zones span') }; });
    this.recent = []; this.low = []; this.said = 0; this.word = ''; this.ref = null; this.off();
  }
  /* speech: level of the recording in Voice, or null. */
  reference(speech, noise = null) { this.ref = speech; this.floor = noise; this.low = []; }
  zone() { if (this.ref !== null) return [this.ref - 6, this.ref + 6]; const n = this.floor ?? (this.low.length > 10 ? [...this.low].sort((a, b) => a - b)[Math.floor(this.low.length * .1)] : -65); return [Math.min(-20, Math.max(-55, n + 20)), -12]; }
  off() { this.recent = []; this.word = ''; for (const e of this.els) { e.text.textContent = 'Audio is off'; e.level.style.width = '0'; e.peak.hidden = true; } }
  /* level: dB; peak: largest sample; voiced: whether the page takes it as voice. */
  push(level, peak, voiced, now) {
    this.recent.push([now, level, peak, voiced]); while (now - this.recent[0][0] > 700) this.recent.shift(); if (!voiced && now - (this.lowAt ?? 0) > 200) { this.lowAt = now; this.low.push(level); if (this.low.length > 60) this.low.shift(); }
    const [a, b] = this.zone(), top = Math.max(...this.recent.map(r => r[1])), pk = Math.max(...this.recent.map(r => r[2])), speech = this.recent.filter(r => r[3]).length > this.recent.length * .3;
    const word = pk > .9 || (speech && top > b) ? 'Too loud' : !speech ? 'No speech' : top < a ? 'Too soft' : 'Good';
    for (const e of this.els) { if (!e.box.offsetParent && e.box.offsetParent !== undefined) continue; e.good.style.left = `${pos(a)}%`; e.good.style.width = `${pos(b) - pos(a)}%`; [pos(a) / 2, (pos(a) + pos(b)) / 2, (pos(b) + 100) / 2].forEach((x, i) => { e.names[i].style.left = `${x}%`; }); e.level.style.width = `${pos(level)}%`; e.peak.hidden = false; e.peak.style.left = `${pos(top)}%`; }
    if (word !== this.word ? now - this.said > 500 : now - this.said > 1000) { this.said = now; this.word = word; const t = `${word}${word === 'No speech' ? '' : `, ${top.toFixed(0)} dB`}${this.ref !== null && speech ? ` (${top - this.ref >= 0 ? '+' : '−'}${Math.abs(top - this.ref).toFixed(0)} dB from the recording in Voice)` : ''}${pk > .9 ? '. The microphone is near its limit' : ''}`; for (const e of this.els) { e.text.textContent = t; e.box.dataset.state = word; } }
  }
}
