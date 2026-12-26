"""Do the film's shapes predict the film's sound? Formants computed from traced
postures against formants measured in the sound track at the same instants
(compare Heinz & Stevens, 1964). A few speaker constants are fitted on half of
the items and tested on the other half."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.fit_geometry import *; from vt.acoustics import formants_from_area
from scipy.optimize import least_squares
def postures(M, t, an=KNS):
    i = np.array([np.argmin(abs(M['t'] - q)) for q in t]); av = lambda v: np.mean([v[i + d] for d in (-1, 0, 1)], 0); k = np.degrees(M['ang']) > 98
    ja = av(M['jaw']); tb = av(M['tb']); s = av(M['tb_diff'])
    x = np.tile(NEUTRAL, (len(t), 1)); x[:, 0] = ja; x[:, 1:3] = tb
    gap = np.maximum(av(M['gap']) - LIP0, 0.); x[:, 6] = 0.35 + ja - gap           # lower lip closes to the observed opening
    x[:, 9] = av(M['larynx']); x[:, 3:5] = av(M['tip'])
    return x, gap, np.array(s)
def predict(q, X):
    an = KNS._replace(glottis_y=q[0], epi_area=q[1], ph_b=q[2], oral_b=q[3], lip_len=q[4])
    def f(x): return formants_from_area(*area_function(x.at[4].add(q[5]).at[3].add(q[6]), an))
    return jax.vmap(f)(X)
if __name__ == '__main__':
    M = dict(np.load(f'{DATA}/features.npz')); lag = np.load('results/sync.npz')['lag']; E = json.load(open('results/film_events.json'))
    for e, l in zip(E, lag): e['lag'] = float(l)
    E = [e for e in E if e['item'] not in ("hə'nɛ", "hə'zɛ", "hə'pɛn", "i'ɑ")]
    F = np.array([e['F'] for e in E]); t = np.array([e['t_v'] * .001 - e['lag'] for e in E]); X, gap, s = postures(M, t); X = jnp.array(X)
    F[(F[:, 2] > 3200), 2] = np.nan; P = jax.jit(predict); q0 = np.array([-6.9, .5, 1., 1., .8, 0., 0.]); sd = np.array([.4, .15, .15, .2, .2, .3, .3])
    def res(q, tr): r = np.log(np.array(P(q, X))[tr] / F[tr]) * [1, 1, .5]; return np.r_[np.nan_to_num(r).ravel() * 12, (q - q0) / sd * .35]
    idx = np.arange(len(E)); out = {}
    for name, tr, te in (('A->B', idx % 2 == 0, idx % 2 == 1), ('B->A', idx % 2 == 1, idx % 2 == 0), ('all', idx >= 0, idx >= 0)):
        q = least_squares(res, q0, args=(tr,)).x; p = np.array(P(q, X)); e = p / F - 1
        out[name] = (q, p); print(name, 'constants', q.round(2), 'median |error| % held out F1 F2 F3', (100 * np.nanmedian(abs(e[te]), 0)).round(1), 'bias', (100 * np.nanmean(e[te], 0)).round(1), 'r', [round(float(np.corrcoef(np.log(p[te][:, j]), np.log(F[te][:, j]))[0, 1]), 2) for j in (0, 1)])
    q, p = out['all']; np.save('results/kns_constants.npy', q)
    seen = []
    for e, a, b, g, x in zip(E, F, p, gap, X):
        print(e['item'], 'trackers differ %.2f' % s[len(seen)], a, b.round().astype(int), 'gap %.2f' % g, np.round(np.array(x[:3]), 2)); seen.append(1)
