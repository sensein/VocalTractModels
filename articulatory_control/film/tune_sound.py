"""Tune source levels on 8 items. Voice, aspiration (open glottis), breath noise in voicing, and frication are rendered apart
and added as powers, so levels can be searched without rendering again."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.compare_sound import *; from multiprocessing import get_context; import itertools
TUNE = [0, 3, 6, 9, 12, 15, 18, 21]; FA = [300, 500, 800, 1300, 2000, 4000, 1e5]; LEAD = [0, 2, 4, 6]
Z = dict(voice=0., asp=0., asp_v=0., fric=0.)
def parts(i):
    """Folds source: components in power, each at the levels set by the pressure track."""
    q = items()[i]; R = lambda **k: 10 ** (mel(render_folds(q, {**P0, **Z, 'fa': 1e5, **k})) / 10) - 1e-12; V = [R(voice=1., lead=l) for l in LEAD]
    return dict(name=q['name'], ref=mel(ref(q['t0'], 2 * cut(q) * 40)), V=V, A=R(asp=1.), B=R(asp_v=1.), F=R(fric=1.))
CF = 700 * (10 ** (np.linspace(2595 * np.log10(1 + 90 / 700), 2595 * np.log10(1 + 5200 / 700), BANDS + 2) / 2595) - 1)[1:-1]
def score(P, l, fa, a, b, f):
    S = P['V'][l] / (1 + (CF[:, None] / fa) ** 2) + a ** 2 * P['A'] + b ** 2 * P['B'] + f ** 2 * P['F']; x = 10 * np.log10(S + 1e-12); r = P['ref']; n = min(x.shape[1], r.shape[1]); x, r = x[:, :n], r[:, :n]; ok = r > NOISE[:, None] + 8; g = np.median((r - x)[ok]); y = np.maximum(x + g, NOISE[:, None] + 3); return np.abs(y - r)[ok].mean()
if __name__ == '__main__':
    with get_context('spawn').Pool(4) as p: Q = p.map(parts, TUNE, chunksize=1)
    pickle.dump(Q, open(f'{DATA}/tune.pkl', 'wb')); best = (99,); cur = dict(l=1, fa=1300, a=1., b=.1, f=3.)
    for _ in range(3):
        for k, vals in (('l', range(4)), ('fa', FA), ('a', (.03, .1, .3, .6, 1, 2, 4)), ('b', (.01, .03, .1, .2, .4)), ('f', (.3, 1, 2, 3, 6, 12))):
            s = [(np.mean([score(P, **{**cur, k: v}) for P in Q]), v) for v in vals]; cur[k] = min(s)[1]; print(k, [(round(float(e), 2), v) for e, v in s]) if _ == 2 else None
    print(cur, min(s)[0])
