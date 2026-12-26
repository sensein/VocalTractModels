"""Posture of the model for every film frame, from the traced contours.

Observed: incisor separation (jaw), tongue dorsum and root (tongue body), lip
edges, hyoid height, nasopharyngeal airway. Not observed: tongue tip and glottis.
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import jax, jax.numpy as jnp, numpy as np
from scipy.ndimage import median_filter
from vt.geometry import *
PX = 28.0            # film pixels per cm (film/scale_check.py)
LIP0 = 0.          # opening read from the traces while the lips are closed, cm
def load(p=f'{DATA}/soft.npz', an=KNS):
    S = np.load(p); L = np.load(f'{DATA}/lower_lip.npz'); lo, u = median_filter(L['top'], 3), median_filter(np.percentile(S['up'], 80, axis=1), 3); a = S['ang']; cx, cy = S['cxy']; r = S['dors']
    X = 4 + (cx + r * np.cos(a) - 335) / PX; Y = 1.6 - (cy - r * np.sin(a) - 70) / PX
    ry = 1.6 - (S['yy'] - 70) / PX; rx = 4 + (S['root'] - 335) / PX
    jaw = (S['Linc'][:, 1] - 70) / PX; hy = -(median_filter(S['hy'][:, 1], 5)) / PX
    return dict(t=(np.arange(len(r)) + int(S['S0'])) / 30, X=X, Y=Y, rx=rx, ry=ry, ang=a, jaw=jaw, up=(70 - S['up'].mean(1)) / PX, lo=(70 - lo) / PX, gap=np.maximum((lo - u) / PX, -.1), hy=hy, S=S)
def model_res(tb, ja, X, Y, rx, ry, an=KNS):
    x = jnp.zeros(13).at[0].set(ja).at[1].set(tb[0]).at[2].set(tb[1])
    c, _ = tongue(x, an); r = an.body_r
    d = jnp.sqrt((X - c[0]) ** 2 + (Y - c[1]) ** 2) - r
    yj = c[1] - 0.75 * r; xj = c[0] - r * jnp.sqrt(1 - .75 ** 2); y0 = an.glottis_y + an.epi_len
    e = an.epi_x + an.epi_k * tb[0]; f = jnp.clip((ry - y0) / (yj - y0), 0, 1); root = e + (xj - e) * f
    circ = c[0] - r * jnp.sqrt(jnp.maximum(1 - ((ry - c[1]) / r) ** 2, 1e-3)); m = jnp.where(ry > yj, circ, root)
    return jnp.concatenate([d, 0.6 * (rx - m)])
def fit1(ja, X, Y, rx, ry, an=KNS, w=None):
    J = jax.jacfwd(model_res)
    def it(tb, _):
        r = model_res(tb, ja, X, Y, rx, ry, an); j = J(tb, ja, X, Y, rx, ry, an); q = 1 / (1 + (r / .25) ** 2)
        H = (j * q[:, None]).T @ j + 1e-3 * jnp.eye(2); return tb - jnp.linalg.solve(H, (j * q[:, None]).T @ r + 1e-3 * tb), None
    tb, _ = jax.lax.scan(it, jnp.zeros(2), None, length=20); r = model_res(tb, ja, X, Y, rx, ry, an)
    return tb, jnp.sqrt(jnp.median(r ** 2)) * 1.48
fit_all = jax.jit(jax.vmap(fit1, in_axes=(0, 0, 0, 0, None, None)), static_argnums=())
if __name__ == '__main__':
    M = load(); k = (np.degrees(M['ang']) > 98); fr = (M['t'] > 3.3) & (M['t'] < 45.3)
    for R in (2.2, 2.45, 2.7, 2.9):
        an = KNS._replace(body_r=R); tb, s = fit_all(M['jaw'][fr], M['X'][fr][:, k], M['Y'][fr][:, k], M['rx'][fr], M['ry'], an)
        print('R', R, 'robust residual cm', np.percentile(s, [10, 50, 90]).round(3), 'TB range', np.percentile(tb, [1, 50, 99], axis=0).round(2).tolist())
