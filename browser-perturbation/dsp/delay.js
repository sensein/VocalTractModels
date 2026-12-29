/* Round-trip delay from a recording of repeated sweeps. */
export function makeProbe(fs, ms = 15, f0 = 700, f1 = 6000) {
  const n = Math.round(ms * fs / 1000), p = new Float32Array(n);
  for (let i = 0; i < n; i++) { const t = i / fs, T = n / fs; p[i] = Math.sin(2 * Math.PI * (f0 * t + (f1 - f0) * t * t / (2 * T))) * (0.5 - 0.5 * Math.cos(2 * Math.PI * (i + 0.5) / n)); }
  return p;
}
/* rec: microphone samples from the start of the test; returns the delay of each
   sweep in ms, their median and range, and the strength of the match (0 to 1). */
const mid = l => l.map(r => r.amp).sort((a, b) => a - b)[l.length >> 1];
export function measureDelay(rec, probe, fs, periodMs = 450, count = 12, maxMs = 400) {
  const P = Math.round(periodMs * fs / 1000), L = probe.length, max = Math.round(Math.min(maxMs, periodMs - 20) * fs / 1000);
  let ep = 0; for (const v of probe) ep += v * v;
  const runs = [], sum = new Float64Array(max);
  for (let k = 0; k < count; k++) {
    const s = k * P; if (s + max + L > rec.length) break;
    let e = 0; for (let i = 0; i < L; i++) e += rec[s + i] ** 2;
    let best = 0, at = 0, amp = 0;
    for (let d = 0; d < max; d++) {
      let c = 0; for (let i = 0; i < L; i++) c += rec[s + d + i] * probe[i];
      const v = c / Math.sqrt(ep * e + 1e-12); sum[d] += v; if (Math.abs(v) > Math.abs(best)) { best = v; at = d; amp = c / ep; }
      e += rec[s + d + L] ** 2 - rec[s + d] ** 2;
    }
    runs.push({ ms: at / fs * 1000, match: Math.abs(best), amp: Math.abs(amp) });
  }
  // A sweep counts only where the match is clear, since silence and noise also have a largest value.
  const good = runs.filter(r => r.match > 0.4), q = good.map(r => r.ms).sort((a, b) => a - b), n = q.length;
  const med = n ? (n % 2 ? q[(n - 1) / 2] : (q[n / 2 - 1] + q[n / 2]) / 2) : null, near = q.filter(v => Math.abs(v - med) < 3);
  const ok = n >= count / 2 && near.length >= 0.8 * n;
  const ma = runs.map(r => r.match).sort((a, b) => a - b), aa = runs.map(r => r.amp).sort((a, b) => a - b), h = Math.floor(runs.length / 2);
  return { ok, medianMs: ok ? med : null, minMs: ok ? near[0] : null, maxMs: ok ? near[near.length - 1] : null, used: near.length, count: runs.length, match: ma[h] ?? 0, amp: aa[h] ?? 0, driftDb: ok && good.length >= 6 ? 20 * Math.log10(mid(good.slice(-3)) / mid(good.slice(0, 3))) : null, runs };
}
