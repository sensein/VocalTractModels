"""Static inversion: articulator postures for formant and constriction goals."""
import jax, jax.numpy as jnp, numpy as np
from .geometry import *
from .acoustics import formants_from_area
VOWELS = {  # adult male means, Peterson & Barney (1952)
 "i": (270, 2290, 3010), "I": (390, 1990, 2550), "E": (530, 1840, 2480), "ae": (660, 1720, 2410),
 "a": (730, 1090, 2440), "U": (440, 1020, 2240), "u": (300, 870, 2240), "V": (640, 1190, 2390), "@": (500, 1500, 2500)}
_lo, _hi = jnp.array(LO[:N_ORAL]), jnp.array(HI[:N_ORAL]); _sc = jnp.array(SCALE[:N_ORAL]); _n = jnp.array(NEUTRAL[:N_ORAL])
def full(xo): return jnp.concatenate([xo, jnp.array(NEUTRAL[N_ORAL:])])
def fmt(xo, an=GEN):
    A, L = area_function(full(xo), an); return formants_from_area(A, L)

def res(z, F, wF, con, wc, reg, ref, an):
    x = _lo + (_hi - _lo) * jax.nn.sigmoid(z)
    r = [wF * jnp.log(fmt(x, an) / F) * 30, reg * (x - ref) / _sc]
    c = constrictions(full(x), an)
    r.append(wc * (c - con) * 10)
    # keep unintended constrictions open
    r.append(5 * jax.nn.relu(0.25 - c) * (wc == 0))
    return jnp.concatenate(r)
_r = jax.jit(res); _J = jax.jit(jax.jacfwd(res))
def solve(F=None, con=None, reg=0.12, an=GEN, x0=None, iters=150, ref=None):
    ref = np.array(NEUTRAL[:N_ORAL] if ref is None else ref[:N_ORAL])
    wF = np.array([1., 1., .4]) if F is not None else np.zeros(3); F = np.array(F if F is not None else [500., 1500, 2500])
    c = np.array([np.nan] * 4 if con is None else con, float); wc = (~np.isnan(c)).astype(float); c = np.nan_to_num(c)
    best = None
    for s in range(1 if x0 is not None else 6):
        rng = np.random.default_rng(s)
        x = np.array(NEUTRAL[:N_ORAL] if x0 is None else x0[:N_ORAL]) + (0 if s == 0 else 1) * rng.normal(size=N_ORAL) * SCALE[:N_ORAL] * .7
        p = np.clip((x - LO[:N_ORAL]) / (HI - LO)[:N_ORAL], .02, .98); z = np.log(p / (1 - p)); lam = 1.
        r = np.array(_r(z, F, wF, c, wc, reg, ref, an)); e = r @ r
        for _ in range(iters):
            J = np.array(_J(z, F, wF, c, wc, reg, ref, an)); H = J.T @ J
            dz = -np.linalg.solve(H + lam * np.diag(np.diag(H) + 1e-3), J.T @ r); dz = np.clip(dz, -1, 1)
            r2 = np.array(_r(z + dz, F, wF, c, wc, reg, ref, an)); e2 = r2 @ r2
            if e2 < e:
                if e - e2 < 1e-7 * e: break
                z, r, e, lam = z + dz, r2, e2, lam / 3
            else:
                lam *= 4
                if lam > 1e8: break
        if best is None or e < best[0]: best = (e, z)
    z = best[1]; x = np.array(_lo + (_hi - _lo) * jax.nn.sigmoid(z))
    return x
