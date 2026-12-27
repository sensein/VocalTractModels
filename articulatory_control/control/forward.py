"""Internal forward model learned from babbling: articulators -> (log F1-F3, four
constriction degrees). A small network; its Jacobian is what every controller uses."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import jax, jax.numpy as jnp, numpy as np
from vt.geometry import *; from vt.acoustics import formants_from_area
SC = jnp.array(SCALE[:N_ORAL]); MID = jnp.array(NEUTRAL[:N_ORAL])
def truth(xo, an=KNS):
    if len(xo) > N_ORAL: an = an._replace(lip_sp=xo[N_ORAL]); xo = xo[:N_ORAL]
    x = jnp.concatenate([xo, jnp.array(NEUTRAL[N_ORAL:])]); return jnp.concatenate([jnp.log(formants_from_area(*area_function(x, an))), constrictions(x, an)])
SPREAD = (-.4, .6, .25)                                  # lowest, highest, and typical spreading of the lip corners, the optional 11th input
def net(p, xo):
    h = (xo - (MID if xo.shape[-1] == N_ORAL else jnp.r_[MID, 0.])) / (SC if xo.shape[-1] == N_ORAL else jnp.r_[SC, SPREAD[2]]) / 1.5
    for W, b in p['l'][:-1]: h = jnp.tanh(h @ W + b)
    return (h @ p['l'][-1][0] + p['l'][-1][1]) * p['s'] + p['m']
def train(n=24000, steps=7000, seed=0, size=(160, 160), spread=False):
    rng = np.random.default_rng(seed); u = rng.beta(1.3, 1.3, (n, N_ORAL)); X = LO[:N_ORAL] + (HI - LO)[:N_ORAL] * u
    g = NEUTRAL[:N_ORAL] + rng.normal(size=(n, N_ORAL)) * SCALE[:N_ORAL]; X = np.where(rng.random((n, 1)) < .5, X, np.clip(g, LO[:N_ORAL], HI[:N_ORAL]))
    if spread: X = np.c_[X, SPREAD[0] + (SPREAD[1] - SPREAD[0]) * rng.beta(1.3, 1.3, n)]
    f = jax.jit(jax.vmap(truth)); Y = np.concatenate([np.array(f(jnp.array(X[i:i + 2000]))) for i in range(0, n, 2000)])
    ok = np.isfinite(Y).all(1); X, Y = X[ok], Y[ok]; m, s = Y.mean(0), Y.std(0); k = jax.random.PRNGKey(seed); L = []; d = [X.shape[1], *size, 7]
    for a, b in zip(d[:-1], d[1:]): k, q = jax.random.split(k); L.append((jax.random.normal(q, (a, b)) / np.sqrt(a), jnp.zeros(b)))
    p = dict(l=L, s=jnp.array(s), m=jnp.array(m)); Xt, Yt = jnp.array(X[:-2000]), jnp.array(Y[:-2000])
    loss = lambda L, x, y: jnp.mean(((net(dict(l=L, s=p['s'], m=p['m']), x) - y) / p['s']) ** 2)
    mo = jax.tree.map(jnp.zeros_like, L); ve = jax.tree.map(jnp.zeros_like, L)
    @jax.jit
    def step(L, mo, ve, i, key):
        ix = jax.random.randint(key, (512,), 0, len(Xt)); g = jax.grad(loss)(L, Xt[ix], Yt[ix]); mo = jax.tree.map(lambda a, b: .9 * a + .1 * b, mo, g); ve = jax.tree.map(lambda a, b: .999 * a + .001 * b * b, ve, g)
        lr = 4e-3 * .5 * (1 + jnp.cos(jnp.pi * i / steps)) + 2e-5; return jax.tree.map(lambda w, a, b: w - lr * (a / (1 - .9 ** (i + 1))) / (jnp.sqrt(b / (1 - .999 ** (i + 1))) + 1e-8), L, mo, ve), mo, ve
    for i in range(steps): L, mo, ve = step(L, mo, ve, float(i), jax.random.PRNGKey(i + 1))
    p['l'] = L; e = np.array(net(p, jnp.array(X[-2000:]))) - Y[-2000:]
    return p, dict(F_pct=(100 * np.median(abs(np.expm1(e[:, :3])), 0)).round(2).tolist(), c_cm=np.median(abs(e[:, 3:]), 0).round(3).tolist())
if __name__ == '__main__':
    import pickle; lips = sys.argv[1:] == ['spread']; p, r = train(spread=lips); print('held-out median error', r); pickle.dump(jax.tree.map(np.array, p), open('results/forward_spread.pkl' if lips else 'results/forward.pkl', 'wb'))
