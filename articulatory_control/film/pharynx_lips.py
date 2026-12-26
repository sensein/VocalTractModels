"""What the lips and pharynx add to the tongue body and jaw: tongue-root position beyond what the tongue body explains, and lip
protrusion. Tested by whether each measured signal improves the held-out prediction of vowel formants from traced shapes."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.formants_from_film import *; from scipy.ndimage import median_filter
from film.sentences import SEG; from film.fit_sentences import LAGS
def signals(M):
    rx, ry, t = median_filter(M['rx'], (5, 3)), M['ry'], M['t']; lag = np.load('results/sync.npz')['lag']; E = json.load(open('results/film_events.json')); use = np.zeros(len(t), bool)
    for e, l in zip(E, lag): use |= (t + l > e['v_on'] * .001 - .3) & (t + l < e['v_off'] * .001)
    for i in (0, 1): use |= (t + LAGS[i] > SEG[i][0][1]) & (t + LAGS[i] < SEG[i][-1][2])
    A = np.c_[np.ones(len(t)), M['tb'], M['jaw'], M['tb'] ** 2]; out = {}
    for nm, r in (('upper', (ry > -1.2) & (ry < 0)), ('middle', (ry > -2.4) & (ry <= -1.2)), ('lower', ry <= -2.4)):
        y = rx[:, r].mean(1); w = np.linalg.lstsq(A[use], y[use], rcond=None)[0]; res = y - A @ w; out[nm] = dict(sd=float(y[use].std()), resid=float(res[use].std())); out[nm + '_r'] = res
    L = np.load(f'{DATA}/lips.npz')['lower']; return out, .5 * (out['middle_r'] + out['lower_r']), L - np.median(L[use]), use
if __name__ == '__main__':
    M = dict(np.load(f'{DATA}/features.npz')); S, root, lp, use = signals(M); print({k: v for k, v in S.items() if not k.endswith('_r')}); lag = np.load('results/sync.npz')['lag']; E = json.load(open('results/film_events.json'))
    for e, l in zip(E, lag): e['lag'] = float(l)
    E = [e for e in E if e['item'] not in ("hə'nɛ", "hə'zɛ", "hə'pɛn", "i'ɑ")]; F = np.array([e['F'] for e in E]); t = np.array([e['t_v'] * .001 - e['lag'] for e in E]); X, gap, s = postures(M, t); i = np.array([np.argmin(abs(M['t'] - q)) for q in t]); av = lambda v: np.mean([v[i + d] for d in (-1, 0, 1)], 0); R, P_ = av(root), av(lp); F[F[:, 2] > 3200, 2] = np.nan
    def pred(q, X, r):
        an = KNS._replace(glottis_y=q[0], epi_area=q[1], ph_b=q[2], oral_b=q[3], lip_len=q[4]); return jax.vmap(lambda x, r: formants_from_area(*area_function(x.at[4].add(q[5]).at[3].add(q[6]), an._replace(epi_x=an.epi_x + r))))(X, r)
    J = jax.jit(pred); q0 = np.array([-6.9, .5, 1., 1., .8, 0., 0.]); sd = np.array([.4, .15, .15, .2, .2, .3, .3]); idx = np.arange(len(E)); out = dict(regions={k: v for k, v in S.items() if not k.endswith('_r')})
    for nm, ur, ul in (('tongue body, jaw, lip opening', 0, 0), ('+ lip protrusion', 0, 1), ('+ tongue root', 1, 0), ('+ both', 1, 1)):
        x = X.copy(); x[:, 7] = np.clip(.3 + ul * P_, 0, 1.2); r = R * ur; A = []
        for tr in (0, 1):
            f = lambda q: np.r_[np.nan_to_num(np.log(np.array(J(q, jnp.array(x), jnp.array(r)))[idx % 2 == tr] / F[idx % 2 == tr]) * [1, 1, .5]).ravel() * 12, (q - q0) / sd * .35]; q = least_squares(f, q0, max_nfev=12).x; A.append((np.abs(np.log(np.array(J(q, jnp.array(x), jnp.array(r))) / F)))[idx % 2 != tr])
        A = np.concatenate(A); out[nm] = dict(median=(100 * np.nanmedian(A, 0)).round(1).tolist(), mean=(100 * np.nanmean(A, 0)).round(1).tolist()); print(nm, out[nm])
    v = np.array([e['item'][-1] for e in E]); print('root by vowel', {k: round(float(R[v == k].mean()), 2) for k in 'iɪɛæɑʊu' if (v == k).any()}, 'protrusion', {k: round(float(P_[v == k].mean()), 2) for k in 'iɪɛæɑʊu' if (v == k).any()}); json.dump(out, open('results/pharynx_lips.json', 'w'), indent=0); np.savez(f'{DATA}/root_lips.npz', root=root, lp=lp, t=M['t'])
