"""E6. What stays constant in the film? Position of each articulator at consonant
events regressed on its position in the following vowel (slope 0: the consonant fixes the
articulator; slope 1: the vowel does), and held-out prediction of whole trajectories by a
fixed-posture model (alpha = 1) against a model in which the vowel shows through the
consonant (alpha < 1)."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np
F = np.load(f'{DATA}/features.npz'); lag = np.load('results/sync.npz')['lag']; E = json.load(open('results/film_events.json')); t = F['t']
sm = lambda v: np.convolve(np.pad(v, 1, mode='edge'), [.25, .5, .25], 'valid')
CH = dict(jaw=sm(F['jaw']), body_x=sm(F['tb'][:, 0]), body_y=sm(F['tb'][:, 1]), lip_gap=sm(F['gap']), hyoid=sm(F['hy'] - np.median(F['hy'])))
at = lambda ch, q: np.interp(q, t, CH[ch])
items = []
for e, l in zip(E, lag):
    n = e['item'].replace("'", '')
    if not n.startswith('hə') or n[2] not in 'ptkdnsz': continue
    v0 = e['schwa'][1]; on = e['v_on'] if len(e['voiced']) > 1 else None
    if on is None: on = v0 = None
    if n[2] == 'n': v0, on = 13125, 13320             # nasal murmur, read from the spectrogram
    if n[2] == 'z': v0, on = 15830, 16010
    rel = e.get('burst') or on; items.append(dict(n=n, C=n[2], V=n[3], sch=(np.mean(e['schwa']) if n[2] not in 'nz' else v0 - 40) * .001 - l, clo=v0 * .001 - l, mid=.5 * (v0 + rel) * .001 - l, rel=rel * .001 - l, vow=e['t_v'] * .001 - l if n[2] not in 'nz' else on * .001 + .1 - l, off=e['v_off'] * .001 - l))
def slope(x, y):
    A = np.c_[x, np.ones(len(x))]; b, r, *_ = np.linalg.lstsq(A, y, rcond=None); s2 = ((y - A @ b) ** 2).sum() / max(len(x) - 2, 1); return b[0], np.sqrt(s2 * np.linalg.inv(A.T @ A)[0, 0])
T = [i for i in items if i['C'] == 't']; print(len(items), 'items;', len(T), '/t/ items:', ' '.join(i['n'] for i in T)); res = {}
print('slope on vowel position (s.e.) for /t/, and range over vowels (cm)')
for ch in CH:
    xv = np.array([at(ch, i['vow']) for i in T]); r = {}
    for ev in ('sch', 'clo', 'mid', 'rel'):
        y = np.array([at(ch, i[ev]) for i in T]); s, se = slope(xv, y); r[ev] = (s, se, y.std())
    res[ch] = r; print('%-8s' % ch, 'vowel sd %.2f' % xv.std(), ' '.join('%s %.2f (%.2f) sd %.2f;' % (k, *v) for k, v in r.items()))
# --- trajectory models: linear in phoneme targets once alpha and the vowel onset lead are given
DT = .005; W = dict(jaw=22., body_x=22., body_y=22., lip_gap=26., hyoid=16.)
SH = [0.]
def basis(i, w, lead):
    q = np.arange(i['sch'] - .15, i['off'], DT); c = ((q >= i['clo'] - .05) & (q < i['rel'] - .05 - SH[0])).astype(float); v = (q >= i['clo'] - .05 + (.0 if lead is None else -lead)).astype(float); v = np.maximum(v, 0)
    def filt(u):
        x, d = u[0], 0.; o = np.empty(len(u))
        for k, z in enumerate(u): d += DT * (w * w * (z - x) - 2 * w * d); x += DT * d; o[k] = x
        return o
    return q, filt(c), filt(v * (1 - c)), filt(v * c), filt((1 - v) * (1 - c)), filt((1 - v) * c)
Cs, Vs = 'ptkdnsz', ['ɛ', 'ɑ', 'i', 'ɪ', 'æ', 'ʊ', 'u']
def design(i, w, al, lead):
    """During the consonant: target = al * C + (1 - al) * (vowel or schwa under way)."""
    q, c, v, vc, s, sc = basis(i, w, lead); X = np.zeros((len(q), len(Cs) + len(Vs) + 1)); X[:, Cs.index(i['C'])] = al * c; X[:, len(Cs) + Vs.index(i['V'])] = v + (1 - al) * vc; X[:, -1] = s + (1 - al) * sc; k = q > i['sch'] - .02
    return q[k][::4], X[k][::4]
def cv(ch, al, lead, only=None):
    D = [design(i, W[ch], al, lead) for i in items]; Y = [at(ch, q) for q, _ in D]; err = {}
    for j, i in enumerate(items):
        if sum(o['C'] == i['C'] for o in items) < 2 or sum(o['V'] == i['V'] for o in items) < 2: continue
        X = np.concatenate([D[m][1] for m in range(len(items)) if m != j]); y = np.concatenate([Y[m] for m in range(len(items)) if m != j]); mu = y.mean()
        b = np.linalg.solve(X.T @ X + .05 * np.eye(X.shape[1]), X.T @ (y - mu * X.sum(1))) + mu; err[i['n'] + str(j)] = np.sqrt(((D[j][1] @ b - Y[j]) ** 2).mean())
    return err
print('\nheld-out trajectory error (cm): fixed consonant posture vs vowel showing through'); AL = np.arange(0, 1.01, .1); LE = (0., .05, .10, .15); out = {}
for ch in CH:
    fx = min((cv(ch, 1., 0.) for _ in (0,)), key=lambda d: np.mean(list(d.values()))); best = min(((np.mean(list(cv(ch, a, l).values())), a, l) for a in AL for l in LE)); fr = cv(ch, best[1], best[2]); d = np.array([fx[k] - fr[k] for k in fx]); rng = np.random.default_rng(0); bs = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(2000)]
    prof = [round(float(min(np.mean(list(cv(ch, a, l).values())) for l in LE)), 3) for a in AL[::2]]
    out[ch] = dict(fixed=np.mean(list(fx.values())), free=best[0], alpha=best[1], lead=best[2], ci=np.percentile(bs, [2.5, 97.5]).tolist(), n=len(d), profile=prof)
    print('%-8s n=%d fixed %.3f free %.3f at alpha %.1f, vowel lead %.0f ms; gain CI [%.3f, %.3f]; alpha profile 0..1 %s' % (ch, len(d), out[ch]['fixed'], best[0], best[1], best[2] * 1000, *out[ch]['ci'], prof))
print('\nfixed posture, but each articulator may leave the consonant early (own timing)')
for ch in CH:
    r = {}
    for sh in (0., .03, .06, .09, .12): SH[0] = sh; r[sh] = np.array(list(cv(ch, 1., 0.).values()))
    SH[0] = 0.; b = min(r, key=lambda k: r[k].mean()); fr = np.array(list(cv(ch, out[ch]['alpha'], out[ch]['lead']).values())); d = r[b] - fr; rng = np.random.default_rng(1); bs = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(2000)]
    out[ch]['timed'] = dict(shift=b, err=r[b].mean(), ci=np.percentile(bs, [2.5, 97.5]).tolist()); print('%-8s error %.3f leaving %.0f ms early; vowel-through model better by %.3f, CI [%.3f, %.3f]' % (ch, r[b].mean(), b * 1000, d.mean(), *out[ch]['timed']['ci']))
json.dump(dict(slopes=res, traj=out), open('results/coarticulation.json', 'w'), default=float)
