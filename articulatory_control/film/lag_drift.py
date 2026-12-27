"""Does the delay of the sound behind the picture change within a sentence? The traced shapes are moved in time against the sound, and two
separate cues are compared with it: the formants computed from the shapes against the measured ones in vowels, and the contacts of the lips and
tongue with the palate against the closures in the sound. A line (delay at the first and last vowel) is compared with one constant delay.
results/lag_drift.json"""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.sentences import *; from film.lags import Lag
G = np.arange(-.25, .1501, .005)
Z = jax.jit(jax.vmap(lambda q: (lambda x: jnp.r_[jnp.log(formants_from_area(*area_function(x, KNS))), constrictions(x, KNS)])(jnp.concatenate([q, jnp.array(NEUTRAL[NO:])]))))
def cost(si):
    S, x0, m = sent_spec(si, 0.); w = np.array(S.wF) > 0; Ft = np.array(S.F); t = m['t']; clo = (np.array(S.wc) > 0) & (np.array(S.c) < 0); E = np.zeros((len(G), len(t))); C = np.zeros_like(E)
    for n, l in enumerate(G):
        x = np.stack([np.interp(t - l, FT['t'], FX[:, k]) for k in range(NO)], 1); x = np.clip(x, LO[:NO] + .02, HI[:NO] - .02); x[:, 8] = 0; z = np.array(Z(jnp.array(x))); E[n] = np.minimum(abs(z[:, :2] - Ft[:, :2]), .4).mean(1) * w; c = z[:, 3:]; C[n] = (np.clip(c - .05, 0, .4) * clo).sum(1) + (np.clip(.12 - c, 0, .2) * 2 * w[:, None]).sum(1)
    return t, w, E, C
if __name__ == '__main__':
    out = {}; g = np.arange(-.2, .1201, .005)
    for si in (0, 1):
        t, w, E, C = cost(si); e = np.where(w)[0][[0, -1]]; u = (t - t[e[0]]) / (t[e[1]] - t[e[0]]); ix = np.arange(len(t)); r = dict(first_vowel_s=round(float(t[e[0]]), 2), last_vowel_s=round(float(t[e[1]]), 2))
        for nm, M in (('formants', E / w.sum()), ('contacts', C / len(t)), ('both', E / w.sum() + C / len(t))):
            f = lambda a, b: M[np.clip(np.round((a + (b - a) * u - G[0]) / .005).astype(int), 0, len(G) - 1), ix].sum(); L = min((f(a, b), a, b) for a in g for b in g); K = min((f(a, a), a) for a in g); r[nm] = dict(line_s=[round(float(L[1]), 3), round(float(L[2]), 3)], line_cost=round(float(L[0]), 3), constant_s=round(float(K[1]), 3), constant_cost=round(float(K[0]), 3))
        out[f'sentence {si + 1}'] = r; print(si + 1, r)
    json.dump(out, open('results/lag_drift.json', 'w'), indent=1)
