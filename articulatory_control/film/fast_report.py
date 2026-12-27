"""Tongue surface against points marked in single frames: earlier trace, new trace with weights that never saw the frame, and the final set.
Writes results/tongue_fast.json. fast_report.py OLD.pkl (outline kept from before: TP, NT)"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np; from film import outline as O, check_fast as C, track_fast as F; from film.track_tongue import CEN, ANG, S0
def held():
    h = np.load(f'{DATA}/tongue_fast_held.npz')
    def f(k): a = np.r_[ANG[ANG > h['end'][k]], h['end'][k]]; r = np.interp(a, ANG[::-1], h['r'][k][::-1]); a = np.radians(a); return np.c_[CEN[0] + r * np.cos(a), CEN[1] - r * np.sin(a)]
    return f
def resample(P, ang=np.arange(36, 100, 8.)): d = P - CEN; a = np.degrees(np.arctan2(-d[:, 1], d[:, 0])) % 360; r = np.hypot(*d.T); o = np.argsort(a); return np.interp(ang, a[o], r[o])
if __name__ == '__main__':
    v = pickle.load(open(sys.argv[1], 'rb')); old = lambda k: v['TP'][k][:v['NT'][k]]; new = lambda k: O.TP[k][:O.NT[k]]; out = {}
    M = C.M; ev = ('test', 'tune')
    for m in M.values(): m['all'] = m['set']; m['set'] = 'events' if m['set'] in ev else m['set']
    for n, c, s in (('earlier', old, ('events', 'extra')), ('new, held out', held(), ('events', 'extra'))): out[n] = C.evaluate(c, sets=('events',))['events']; e = np.concatenate([C.dist(m['front'], c(int(f) - S0)) for f, m in M.items() if m['set'] == 'extra']); out[n]['extra_front'] = np.percentile(np.abs(e), [50, 90]).round(2).tolist()
    for n, c in (('earlier', old), ('new', new)):
        m9 = {f: m for f, m in M.items() if m['set'] == 'final'}; e = np.concatenate([C.dist(m['front'], c(int(f) - S0)) for f, m in m9.items()]); r = np.concatenate([C.dist(m['rear'], c(int(f) - S0)) for f, m in m9.items() if m['rear']]); t = np.array([np.hypot(*(np.array(m['front'][-1]) - c(int(f) - S0)[-1])) / 2.8 for f, m in m9.items()]); out[f'final set, {n}'] = dict(frames=len(m9), front=np.percentile(np.abs(e), [50, 90]).round(2).tolist(), bias=round(float(np.median(e)), 2), rear=np.percentile(np.abs(r), [50, 90]).round(2).tolist(), end=np.percentile(t, [50, 90]).round(2).tolist())
    mo = np.load(f'{DATA}/tongue_fast.npz')['motion']; still = np.where(np.convolve(mo > .3, np.ones(5), 'same') == 0)[0]; still = still[(still > 60) & (still < len(mo) - 3)]
    for n, c in (('earlier', old), ('new', new)): R = np.stack([np.stack([resample(c(k + d)) for k in still]) for d in (-1, 0, 1)]); out[f'jitter in still frames, {n}'] = round(float(np.sqrt(np.mean((R[1] - .5 * (R[0] + R[2])) ** 2) / 1.5) / 2.8), 3)
    out['still frames'] = len(still); json.dump(out, open('results/tongue_fast.json', 'w'), indent=1); [print(a, b) for a, b in out.items()]
