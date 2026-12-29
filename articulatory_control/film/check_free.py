"""Free tongue contour against the marked points: by part of the tongue, movement kept in fast events, and jitter in still frames. check_free.py [held|all]"""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.free_contour import *; import pickle
from film.underside import behind
front = lambda k, P: behind(P, k)[0]          # the contour as film/outline.py uses it: never inside the teeth or the chin
def upper(M): return [(f, m[:apex(m) + 1] if q != "rear" else m, q) for f, m, q in M]          # marks up to the foremost point; the front border below it is checked in film/underside.py
PART = (('hidden middle', lambda p: (p[:, 0] > 205) & (p[:, 0] < 245)), ('blade', lambda p: (p[:, 0] >= 245) & (p[:, 0] < 290) & (p[:, 1] < 70)), ('front face', lambda p: (p[:, 0] >= 290) & (np.arange(len(p)) <= apex(p))), ('tip', lambda p: np.arange(len(p)) == apex(p)))
def table(T, M):
    pc = lambda v: np.percentile(np.concatenate(v) / 2.8, [50, 90]).round(2).tolist(); r = {k: pc([error(T(f), m) for f, m, q in M if q == k]) for k in ('free', 'fast', 'final', 'rear')}
    for nm, c in PART: r['closures, ' + nm] = pc([error(T(f), m)[c(m)] for f, m, q in M if q == 'free'])
    return r
def by_certainty(T, S, M, limit=2.):
    """Error of closure marks beside points that are seen in the frame, and beside points that are hidden or unsure."""
    out = {}; near = lambda P, m: np.hypot(*(P[None] - m[:, None]).transpose(2, 0, 1)).argmin(1)
    for nm, c in (('all parts', lambda p: p[:, 0] > 0),) + PART:
        e = [(error(T(f), m)[c(m)], S[f][near(T(f), m)][c(m)]) for f, m, q in M if q == 'free']; a, b = np.concatenate([x for x, _ in e]) / 2.8, np.concatenate([y for _, y in e]); out[nm] = {n: [int(i.sum())] + (np.percentile(a[i], [50, 90]).round(2).tolist() if i.any() else []) for n, i in (('seen', b < limit), ('unsure', b >= limit))}
    return out
def jitter(T, mo):
    """Frame-to-frame change of still frames (lowest quarter of picture change), mm, distance along the normal over the back and blade."""
    k = np.where((mo < np.percentile(mo[60:-10], 25)) & (np.arange(len(mo)) > 60) & (np.arange(len(mo)) < len(mo) - 10))[0]; return round(float(np.median([np.median(error(T(j), resample(T(j - 1), 6.)[5:-8])) for j in k])) / 2.8, 2)
if __name__ == '__main__':
    import film.outline as O; M = upper(marks()); Z = np.load(f'{DATA}/tongue_free_{(sys.argv + ["held"])[1]}.npz'); old = pickle.load(open(f'{DATA}/outline_v4.pkl', 'rb')); mo = Z['motion']; res = {}
    for nm, T in (('public trace', lambda k: old['TP'][k][:old['NT'][k]]), ('trace on rays from a center', lambda k: O.TP0[k][:O.NT0[k]]), ('free contour, each frame alone', lambda k: front(k, Z['raw'][k])), ('free contour, joined over time', lambda k: front(k, Z['P'][k]))): res[nm] = table(T, M); res[nm]['jitter, still frames'] = jitter(T, mo); print(nm, res[nm], flush=True)
    res['closures by certainty'] = by_certainty(lambda k: front(k, Z['P'][k]), Z['raw_sd'], M); print(res['closures by certainty'])
    json.dump(res, open('results/tongue_free.json', 'w'), indent=1)
