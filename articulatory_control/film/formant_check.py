"""Does linear prediction misplace the film's formants? Ordinary linear prediction is pulled toward strong harmonics. Here (1) both methods are
applied to vowels synthesized with known formants at the film's own F0 values, and (2) to the film's vowels."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.audio import *; from film.harmonic_formants import formants
D5 = np.arange(-20, 21, 5) * .001
def lpc(y, fs, t):
    F = [lpc_formants(y, fs, t + d) for d in D5]; F = [f[:3] for f in F if len(f) >= 3]; return np.median(F, 0) if F else np.full(3, np.nan)
def har(y, fs, t, f0, order=12):
    F = formants(y, fs, t + D5, f0, order=order, rate=10000, top=min(4800, fs * .45)); return np.nanmedian(F, 0)[:3]
def vowel(f0, F, fs=11025, dur=.12):
    n = int(dur * fs); x = np.zeros(n); k = np.arange(1, int(fs * .48 / f0)); f = k * f0; s = 2j * np.pi * f; H = np.ones(len(k), complex) / (1 + 1j * f / 100) ** 1.0 / (1 + 1j * f / 2500)
    for c, b in zip([*F, 3500, 4500, 5500], [60, 90, 130, 180, 250, 300]): p = 2 * np.pi * (-b / 2 + 1j * c); H = H * abs(p) ** 2 / ((s - p) * (s - np.conj(p)))
    return (np.abs(H)[None] * np.cos(2 * np.pi * np.outer(np.arange(n) / fs, f) + np.angle(H)[None])).sum(1) / 50
if __name__ == '__main__':
    y, fs = load(); Z = np.load(f'{DATA}/f0.npz'); E = json.load(open('results/film_events.json')); rows = []; rng = np.random.default_rng(0)
    for e in E:
        t = e['t_v'] * .001; f0 = Z['f0'][np.clip(((t + D5) * 1000).astype(int), 0, len(Z['f0']) - 1)]; f0 = np.where(f0 > 60, f0, np.nan)
        if not np.isfinite(f0).any(): continue
        a, h = lpc(y, fs, t), har(y, fs, t, f0); F = np.array(e['F'][:3]); g = float(np.nanmedian(f0))
        S = []
        for _ in range(12):
            T = F * np.exp(rng.normal(0, .04, 3)); g1 = g * np.exp(rng.normal(0, .06)); v = vowel(g1, T); v = v + rng.normal(0, np.std(v) * .01, len(v)); S.append([lpc(v, fs, .06) / T - 1, har(v, fs, .06, np.full(len(D5), g1)) / T - 1])
        rows.append(dict(item=e['item'], f0=g, lpc=a.round().tolist(), harmonic=h.round().tolist(), syn=np.array(S))); print(e['item'], round(g), a.round(), h.round())
    S = np.concatenate([r.pop('syn') for r in rows]) * 100; d = np.array([np.array(r['lpc']) / r['harmonic'] - 1 for r in rows]) * 100
    out = dict(synthetic={m: dict(bias=np.nanmedian(S[:, i], 0).round(2).tolist(), median_error=np.nanmedian(abs(S[:, i]), 0).round(2).tolist(), p90=np.nanpercentile(abs(S[:, i]), 90, axis=0).round(2).tolist()) for i, m in enumerate(('lpc', 'harmonic'))}, film=dict(median_difference=np.nanmedian(d, 0).round(2).tolist(), median_abs=np.nanmedian(abs(d), 0).round(2).tolist(), p90=np.nanpercentile(abs(d), 90, axis=0).round(2).tolist()), items=rows)
    print(json.dumps({k: out[k] for k in ('synthetic', 'film')}, indent=0)); json.dump(out, open('results/formant_check.json', 'w'), indent=1, ensure_ascii=False)
