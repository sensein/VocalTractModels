"""Where do jitter and shimmer come from in the vocal fold model? One sustained vowel, 24 runs of 1.2 s per condition, with sources switched on alone."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np; from vt.folds import *; from vt.motor import fluctuation; from scipy.signal import butter, sosfilt; from multiprocessing import get_context
SPK = dict(kt=.5, muc=2500., mub=5000., L0=1.8); CT, TA_, LC_, PS_ = .25, .2, .6, 7.
def cycles(ug, sr):
    """Period and peak-to-peak flow of each cycle, from interpolated upward crossings of the mid level."""
    m = .5 * (np.percentile(ug, 95) + np.percentile(ug, 5)); i = np.where((ug[:-1] < m) & (ug[1:] >= m))[0]; t = (i + (m - ug[i]) / (ug[i + 1] - ug[i])) / sr; k = np.r_[True, np.diff(t) > .002]; i, t = i[k], t[k]; return t, np.diff(t), np.array([np.ptp(ug[a:b]) for a, b in zip(i[:-1], i[1:])])
def one(a):
    c, seed = a; rng = np.random.default_rng(seed); n = int(1.5 * SR); up = lambda q: np.interp(np.arange(n) / SR, np.arange(1500) / 1000, q); f = {m: (up(fluctuation(np.full(1500, v), muscle=m, rng=rng, cv=c.get('cv'), groups=10)) if m in c.get('mus', ()) else np.ones(n)) for m, v in (('CT', CT), ('TA', TA_), ('LCA', LC_))}
    p, _ = posture(CT * f['CT'], TA_ * f['TA'], LC_ * f['LCA'], Larynx(**SPK)); ps = c.get('ps', PS_); nz = np.zeros(n)
    if c.get('air'): nz = sosfilt(butter(2, [300, 3000], 'band', fs=SR, output='sos'), rng.normal(size=n)); nz = nz / nz.std() * c['air'] * ps * 980
    ug, *_ = run(p, np.full(n, ps * 980.), nz, SR, np.zeros(n), np.array([.01, .01, 0., 0., 0., 0., 0., 0.])); t, T, A = cycles(ug[int(.3 * SR):], SR)
    if len(T) < 50: return [np.nan] * 7
    d = T - T.mean(); f0 = 1 / T; g = np.arange(t[0], t[-2], .004); x = np.interp(g, t[:-1], f0); x = (x - x.mean()) * np.hanning(len(x)); S = np.abs(np.fft.rfft(x)) ** 2; q = np.fft.rfftfreq(len(x), .004)
    return [f0.mean(), 100 * np.abs(np.diff(T)).mean() / T.mean(), 100 * np.abs(np.diff(A)).mean() / A.mean(), 100 * f0.std() / f0.mean(), (d[1:] * d[:-1]).mean() / (d ** 2).mean() if d.std() > 1e-9 else np.nan, S[(q > .5) & (q < 15)].sum() / S[q > .5].sum(), 100 * A.std() / A.mean()]
COND = {'none': {}, 'cricothyroid units': dict(mus=('CT',)), 'thyroarytenoid units': dict(mus=('TA',)), 'all three muscles': dict(mus=('CT', 'TA', 'LCA')), 'all three, twice as irregular': dict(mus=('CT', 'TA', 'LCA'), cv=.35), 'airflow noise 2% of lung pressure': dict(air=.02), 'airflow noise 5%': dict(air=.05), 'all three and airflow 5%': dict(mus=('CT', 'TA', 'LCA'), air=.05), 'all three, 5 cm H2O': dict(mus=('CT', 'TA', 'LCA'), ps=5.)}
if __name__ == '__main__':
    out = {}
    with get_context('spawn').Pool(3) as P:
        for nm, c in COND.items(): R = np.array(P.map(one, [(c, s) for s in range(24 if c else 1)])); m = np.nanmedian(R, 0); out[nm] = dict(zip(('f0', 'jitter', 'shimmer', 'f0_cv', 'lag1', 'slow_share', 'amp_cv'), m.round(3).tolist())); print(nm, out[nm], flush=True)
    json.dump(out, open('results/voice_variation.json', 'w'), indent=1)
