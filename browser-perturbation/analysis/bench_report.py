"""Summary of the measurements of test/bench.js. Shifted formants and pitch are
measured with Praat, which shares no code with the page."""
import json, sys, numpy as np, parselmouth
from concurrent.futures import ProcessPoolExecutor
D = sys.argv[1] if len(sys.argv) > 1 else '/tmp/bench'
load = lambda n: json.load(open(f'{D}/{n}.json')); q = lambda a, p: float(np.percentile(np.abs(a), p))
def snd(n): return parselmouth.Sound(np.fromfile(f'{D}/{n}.f32', np.float32).astype(float), 48000)
def formants(n, v, a, b):
    f = snd(n).to_formant_burg(time_step=.005, max_number_of_formants=5, maximum_formant=5000 if v == 'low' else 5600, window_length=.03)
    t = np.arange(a, b, .005); return np.array([[f.get_value_at_time(i, u) for i in (1, 2)] for u in t])
def pitch(n, v, a, b):
    p = snd(n).to_pitch_ac(time_step=.005, pitch_floor=60 if v == 'low' else 120, pitch_ceiling=300 if v == 'low' else 500); return np.array([p.get_value_at_time(u) for u in np.arange(a, b, .005)])
def hnr(n, a, b):
    h = snd(n).to_harmonicity_cc(time_step=.01, minimum_pitch=75); v = np.array([h.get_value(u) for u in np.arange(a, b, .01)]); return float(np.nanmedian(v))
def one_shift(o):
    p, h = formants(o['n'] + 'p', o['v'], .2, .5), formants(o['n'], o['v'], .2, .5); r = np.nanmedian(h, 0) / np.nanmedian(p, 0) - 1; i = formants(o['n'] + 'i', o['v'], .2, .5); return [*r, *(np.nanmedian(h, 0) / np.nanmedian(i, 0) - 1), hnr(o['n'], .2, .5) - hnr(o['n'] + 'i', .2, .5)]
def one_pitch(o):
    a = o['on'] + .06; p, h = pitch(o['n'] + 'p', o['v'], a, .8), pitch(o['n'], o['v'], a, .8); c = 1200 * np.log2(h / p); fp, fh = formants(o['n'] + 'p', o['v'], a, .8), formants(o['n'], o['v'], a, .8)
    return [float(np.nanmedian(c)), float(np.nanstd(c)), float(np.mean(~np.isfinite(h))), *(np.nanmedian(fh, 0) / np.nanmedian(fp, 0) - 1), hnr(o['n'], a, .8) - hnr(o['n'] + 'p', a, .8)]
if __name__ == '__main__':
    R = {}
    for name in ('track', 'noise'):
        d = load(name)
        for snr in sorted({o['snr'] for o in d}):
            for v in ('low', 'high'):
                s = [o for o in d if o['v'] == v and o['snr'] == snr]; g = lambda k: np.array([o[k] for o in s]) * 100
                R[f'tracking {v} voice, SNR {snr} dB'] = dict(n=len(s), F1_median=q(g('e1'), 50), F1_p90=q(g('e1'), 90), F1_max=q(g('e1'), 100), F2_median=q(g('e2'), 50), F2_p90=q(g('e2'), 90), F2_max=q(g('e2'), 100), F1_spread=q(g('s1'), 50), F0_cents_median=q(g('ef0') / 100, 50), F0_cents_max=q(g('ef0') / 100, 100), F0_wrong_percent=float(np.mean(g('oct'))), voiced_percent=float(np.mean(g('voiced'))))
    with ProcessPoolExecutor(4) as ex:
        d = load('shift'); r = np.array(list(ex.map(one_shift, d, chunksize=8)))
        for f1, f2 in sorted({(o['f1'], o['f2']) for o in d}):
            for v in ('low', 'high'):
                i = [k for k, o in enumerate(d) if (o['f1'], o['f2']) == (f1, f2) and o['v'] == v]; a = r[i] * 100
                R[f'shift F1 {f1:+.0%} F2 {f2:+.0%}, {v}'] = dict(n=len(i), F1_achieved=float(np.median(a[:, 0])), F1_p10=float(np.percentile(a[:, 0], 10)), F1_p90=float(np.percentile(a[:, 0], 90)), F2_achieved=float(np.median(a[:, 1])), F2_p10=float(np.percentile(a[:, 1], 10)), F2_p90=float(np.percentile(a[:, 1], 90)), F1_from_ideal_median=q(a[:, 2], 50), F1_from_ideal_p90=q(a[:, 2], 90), F2_from_ideal_median=q(a[:, 3], 50), F2_from_ideal_p90=q(a[:, 3], 90), hnr_change_db=float(np.median(a[:, 4]) / 100), level_change_db=float(np.median([d[k]['dlev'] for k in i])), dropouts=float(max(d[k]['drop'] for k in i)))
        d = load('pitch'); r = np.array(list(ex.map(one_pitch, d, chunksize=4)))
        for c in sorted({o['cents'] for o in d}):
            i = [k for k, o in enumerate(d) if o['cents'] == c]; a = r[i]
            R[f'pitch {c:+d} cents'] = dict(n=len(i), achieved=float(np.median(a[:, 0])), p10=float(np.percentile(a[:, 0], 10)), p90=float(np.percentile(a[:, 0], 90)), sd_within=float(np.median(a[:, 1])), unvoiced=float(a[:, 2].max()), F1_change=float(np.median(np.abs(a[:, 3])) * 100), F2_change=float(np.median(np.abs(a[:, 4])) * 100), hnr_change_db=float(np.median(a[:, 5])), identity=max((d[k].get('identity') or 0) for k in i))
    R['glides'] = load('glide'); R['timing'] = load('timing')[0]
    json.dump(R, open(f'{D}/report.json', 'w'), indent=1)
    for k, v in R.items():
        if k == 'glides':
            for g in v: print('glide', g)
        else: print(k, {a: (round(b, 2) if isinstance(b, float) else b) for a, b in v.items()})
