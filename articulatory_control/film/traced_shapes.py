"""Vocal tract shape straight from the outline, without the model's tongue: signed widths on the gridlines of vt/geometry.py for every
frame, and two uses of them. (1) Do the traced shapes alone predict the vowel formants? (2) Tongue parameters, tip included, that give
the model the traced shape."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film import outline as OL; from film.track_lip_outline import opening
from vt.geometry import *; from vt.geometry import areas; from vt.acoustics import formants_from_area; import jax, jax.numpy as jnp, numpy as np; from scipy.optimize import least_squares; from scipy.ndimage import median_filter, uniform_filter1d
PX = 28.; O = np.array([223., 115.]); GL = 318.          # model origin; row of the glottis in the average of frames aligned on the larynx
cm = lambda P: (np.asarray(P, float) - O) * [1, -1] / PX
def cross_polar(P, th):
    """Distance from the origin to polyline P along angles th (inf where it does not reach)."""
    a = np.unwrap(np.arctan2(P[:, 1], P[:, 0])); a = a + (2 * np.pi if a.mean() < -np.pi / 2 else 0); o = np.argsort(a); r = 1 / np.hypot(*P.T); v = np.interp(th, a[o], r[o]); return 1 / v
def widths_of(k):
    n = OL.NT[k]; tg = cm(OL.TP[k][:n]); off = OL.LARX[k]; yg = -(GL + off[1] - O[1]) / PX; y0 = yg + KNS.epi_len; wall = cm(np.c_[OL.W['wall'][k], OL.W['wy']])
    front = cm(OL.front(k)); front = front[np.argsort(front[:, 1])]; yp = y0 - y0 * (np.arange(N_PH) + .5) / N_PH; w_ph = np.interp(yp, front[:, 1], front[:, 0]) - np.interp(yp, wall[::-1, 1], wall[::-1, 0])
    th = np.pi - (np.arange(N_POL) + .5) / N_POL * np.pi / 2; v = OL.velum(k); roof = np.vstack([cm(v[1]), cm(v[2]), cm(OL.HARD)]); w_po = cross_polar(roof, th) - cross_polar(tg, th)
    side = np.maximum(cross_polar(np.vstack([wall[wall[:, 1] < 1.4][::-1], cm([(128, 40), (152, 38), (165, 35)]), cm(OL.HARD)]), th) - cross_polar(roof, th), 0)          # room beside the hanging velum
    xf = 4. * (np.arange(N_FR) + .5) / N_FR; hp = cm(OL.HARD); pal = np.interp(xf, hp[:, 0], hp[:, 1]); up = tg[np.argmax(tg[:, 1]):]; up = up[np.argsort(up[:, 0])]; top = np.interp(xf, up[:, 0], up[:, 1]); L = cm(OL.Q['L'][k]); fl = up[-1, 1] - .4 + (xf - up[-1, 0]) * 0; top = np.where(xf > up[-1, 0], np.minimum(fl, L[1] - .5), top); return np.r_[w_ph, w_po, pal - top], y0, side
def all_shapes():
    q = [widths_of(k) for k in range(len(OL.TP))]; W = np.array([a[0] for a in q]); y0 = np.array([a[1] for a in q]); side = median_filter(np.array([a[2] for a in q]), (3, 1)); g, fr, _ = opening(OL.Q['Z'], OL.Q['L']); return median_filter(W, (3, 1)), y0, g, fr, side
def on_grid(larynx, an=KNS):
    """Traced tongue surface on the model's gridlines, as distance from the model's outer wall (cm), weight 0 where it is not reached, and the front end of the trace. Position, not width, so that the walls do not matter."""
    N = len(OL.TP); xf = 4. * (np.arange(N_FR) + .5) / N_FR; th = np.pi - (np.arange(N_POL) + .5) / N_POL * np.pi / 2; outer = -an.phar_x + (an.pal_y[0] + an.phar_x) * (np.arange(N_POL) + .5) / N_POL; T = np.zeros((N, N_PH + N_POL + N_FR)); ok = np.zeros_like(T)
    for k in range(N):
        tg = cm(OL.TP[k][:OL.NT[k]]); y0 = an.glottis_y + larynx[k] + an.epi_len; yp = y0 - y0 * (np.arange(N_PH) + .5) / N_PH; r = cm(OL.front(k)); r = r[np.argsort(r[:, 1])]; T[k, :N_PH] = np.interp(yp, r[:, 1], r[:, 0]) - an.phar_x; ok[k, :N_PH] = (yp > tg[0, 1]) * .8
        T[k, N_PH:N_PH + N_POL] = outer - cross_polar(tg, th); ok[k, N_PH:N_PH + N_POL] = 1; up = tg[np.argmax(tg[:, 1]):]; up = up[np.argsort(up[:, 0])]; T[k, N_PH + N_POL:] = np.interp(xf, an.pal_x, an.pal_y) - np.interp(xf, up[:, 0], up[:, 1]); ok[k, N_PH + N_POL:] = (xf < up[-1, 0]) * 1.
        g = np.vstack([np.c_[T[k, :N_PH] + an.phar_x, yp], ((outer - T[k, N_PH:N_PH + N_POL]) * np.stack([np.cos(th), np.sin(th)])).T, np.c_[xf, np.interp(xf, an.pal_x, an.pal_y) - T[k, N_PH + N_POL:]]]); e = OL.EDGE[k][:OL.NT[k]]; ok[k] *= np.where(e[np.hypot(*(g[:, None] - tg[None]).transpose(2, 0, 1)).argmin(1)] > .25, 1., .3)          # inferred parts count less
    return T, ok, np.stack([cm(OL.TP[k][:OL.NT[k]])[-1] for k in range(N)])
def fit_tongue(jaw, larynx, an=KNS, G=None, surface=None, tip=.7):
    """Tongue body and tip parameters of the model nearest to the traced surface, all frames, with the jaw and larynx as traced. Compared along
    the gridlines, on the rear, top, and front of the tongue as far as it is seen. Returns (TBx, TBy, TTx, TTy) and the rms distance left (cm)."""
    T, ok, ends = on_grid(larynx, an) if G is None else G; surface = surface or (lambda y: widths(y, an)); X0 = jnp.array(np.tile(NEUTRAL, (len(T), 1))).at[:, 0].set(jaw).at[:, 9].set(larynx)
    lo, hi = jnp.array(LO[1:5]), jnp.array(HI[1:5]); put = lambda p, x: x.at[1:5].set(lo + (hi - lo) * jax.nn.sigmoid(p)); n = N_PH + N_POL + N_FR
    def res(p, x, w, o, e): y = put(p, x); c, t = tongue(y, an); return jnp.concatenate([(surface(y)[:n] - w) * o, tip * (t - e), .03 * p])
    def one(x, w, o, e):
        def it(p, _): r = res(p, x, w, o, e); J = jax.jacfwd(res)(p, x, w, o, e); a = 1 / (1 + (r / .3) ** 2); return p - jnp.clip(jnp.linalg.solve((J * a[:, None]).T @ J + .02 * jnp.eye(4), (J * a[:, None]).T @ r), -.7, .7), None
        p = jax.lax.scan(it, jnp.zeros(4), None, length=30)[0]; r = res(p, x, w, o, e)[:n]; return put(p, x)[1:5], jnp.sqrt((r ** 2).sum() / o.sum())
    q, r = jax.jit(jax.vmap(one))(X0, jnp.array(T), jnp.array(ok), jnp.array(ends)); return np.array(q), np.array(r)
def vowels(): lag = np.load('results/sync.npz')['lag']; E = [dict(e, lag=float(l)) for e, l in zip(json.load(open('results/film_events.json')), lag)]; return [e for e in E if e['item'] not in ("hə'nɛ", "hə'zɛ", "hə'pɛn", "i'ɑ")]
if __name__ == '__main__':
    W, y0, g, fr, side = all_shapes(); t = (np.arange(len(W)) + 48) / 30.005; np.savez(f'{DATA}/shapes.npz', W=W, y0=y0, gap=g, front=fr, side=side, t=t); print('median widths', np.median(W, 0).round(2)); E = vowels(); F = np.array([e['F'] for e in E]); F[F[:, 2] > 3200, 2] = np.nan; i = np.array([np.argmin(abs(t - e['t_v'] * .001 + e['lag'])) for e in E]); av = lambda v: np.mean([v[i + d] for d in (-1, 0, 1)], 0)
    X = jnp.array(np.c_[av(W), np.maximum(av(g), .02), np.maximum(av(g), .02)]); Y0 = jnp.array(av(y0)); PR = jnp.array(av(fr) - np.median(fr)); SD = jnp.array(av(side))
    def pred(q): return jax.vmap(lambda w, y, p, z: formants_from_area(*areas(w.at[N_PH:N_PH + N_POL].add(q[6] * z), y + q[0], p * q[5], KNS._replace(epi_area=q[1], ph_b=q[2], oral_b=q[3], lip_len=q[4]))))(X, Y0, PR, SD)
    P = jax.jit(pred); q0 = np.array([0., .5, 1., 1., .8, .5, .5]); sd = np.array([.4, .15, .15, .2, .3, .5, .3]); idx = np.arange(len(E)); H = []; out = {}
    for h in (0, 1, 2):
        tr = idx % 2 == h if h < 2 else idx >= 0; f = lambda q: np.r_[np.nan_to_num(np.log(np.array(P(q))[tr] / F[tr]) * [1, 1, .5]).ravel() * 12, (q - q0) / sd * .35]; q = least_squares(f, q0, diff_step=1e-3, max_nfev=20, bounds=([-1.2, .2, .5, .5, .2, -.5, 0], [1.2, 1.2, 1.8, 1.8, 2.2, 1.5, 1.2])).x; e = np.array(P(q)) / F - 1
        if h < 2: H.append(np.where(tr[:, None], np.nan, e)); print('half', h, q.round(2), 'held out %', (100 * np.nanmedian(abs(e[~tr]), 0)).round(1))
        else: out = dict(q=q.round(3).tolist(), fit=(100 * np.nanmedian(abs(e), 0)).round(1).tolist()); [print(a['item'], (100 * b).round(0), end=' | ') for a, b in zip(E, e)]
    H = np.nanmean(H, 0); out['held_out'] = (100 * np.nanmedian(abs(H), 0)).round(1).tolist(); out['r'] = [round(float(np.corrcoef(np.log1p(H[:, j]) + np.log(F[:, j]), np.log(F[:, j]))[0, 1]), 3) for j in (0, 1)]; print('\n', out); json.dump(out, open('results/traced_shapes.json', 'w'), indent=1)
