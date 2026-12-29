"""How many film pixels make a centimeter? The calibration grid gives 28 if its pitch is 1 cm, which is not documented. Checks: lengths
in the film against published adult male means, and the scale at which traced shapes best predict the vowel formants."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.formants_from_film import *
def acoustic(scales=np.arange(22, 35, 1.)):
    M = dict(np.load(f'{DATA}/features.npz')); lag = np.load('results/sync.npz')['lag']; E = [dict(e, lag=float(l)) for e, l in zip(json.load(open('results/film_events.json')), lag) if e['item'] not in ("hə'nɛ", "hə'zɛ", "hə'pɛn", "i'ɑ")]; F = np.array([e['F'] for e in E]); t = np.array([e['t_v'] * .001 - e['lag'] for e in E]); X = jnp.array(postures(M, t)[0]); F[F[:, 2] > 3200, 2] = np.nan; q0 = np.array([-6.9, .5, 1., 1., .8, 0., 0.]); sd = np.array([.8, .15, .15, .2, .3, .3, .3]); idx = np.arange(len(E)); R = []
    def pred(q, X, g):
        an = KNS._replace(glottis_y=q[0], epi_area=q[1], ph_b=q[2], oral_b=q[3], lip_len=q[4])
        def f(x): A, L = area_function(x.at[4].add(q[5]).at[3].add(q[6]), an); return formants_from_area(A * g ** 2, L * g)
        return jax.vmap(f)(X)
    P = jax.jit(pred); LT = lambda q: float(area_function(jnp.array(NEUTRAL), KNS._replace(glottis_y=q[0], lip_len=q[4]))[1].sum())
    for s in scales:
        g = 28 / s; er = []; Ls = []
        for h in (0, 1):
            f = lambda q: np.r_[np.nan_to_num(np.log(np.array(P(q, X, g))[idx % 2 == h] / F[idx % 2 == h]) * [1, 1, .5]).ravel() * 12, (q - q0) / sd * .35]; q = least_squares(f, q0, max_nfev=12, diff_step=1e-3).x; er.append(np.abs(np.log(np.array(P(q, X, g)) / F))[idx % 2 != h]); Ls.append(LT(q) * g)
        e = np.concatenate(er); R.append(dict(px_per_cm=float(s), rms=float(np.sqrt(np.nanmean(np.minimum(e[:, :2], .3) ** 2))), median=(100 * np.nanmedian(e, 0)).round(1).tolist(), tract_cm=float(np.mean(Ls)))); print(R[-1])
    return R
if __name__ == '__main__':
    li, me, bd = np.array([322., 88.]), np.array([290., 203.]), np.array([172., 148.]) - np.array([290., 203.]); d = li - me; h = abs(d[0] * bd[1] - d[1] * bd[0]) / np.hypot(*bd); L = [('lower incisor edge to the lower border of the jaw', h, 45.0, 2.1), ('lower edge of C4 to upper edge of C6', 61., 22.0, 1.9)]; out = [dict(length=n, px=float(p), published_mm=m, sd_mm=s, px_per_cm=float(p / m * 10), low=float(p / (m + s) * 10), high=float(p / (m - s) * 10)) for n, p, m, s in L]; [print(o) for o in out]; json.dump(dict(lengths=out, acoustic=acoustic()), open('results/scale.json', 'w'), indent=1)
