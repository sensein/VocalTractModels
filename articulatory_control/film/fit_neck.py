"""Muscles of the soft palate, hyoid, larynx, and pharyngeal wall (vt/neck.py) fitted to the film: the smallest activations that give the tracked movement, how well the
muscles then reproduce it, the pattern by sound, and how far each activation could change without changing the movement. results/neck_muscles.json"""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import vt.neck as N; from film.paths import DATA; import numpy as np, jax, jax.numpy as jnp, film.outline as O; from scipy.interpolate import make_smoothing_spline; from film.fit_controller import EV, LAG_S
from film.fit_sentences import LAGS; from film.sentences import SEG; FPS = 30.005
def tracks():
    """The five coordinates (cm) for every frame. Soft palate: how far the port is closed from its opening at rest (5 mm, about the widest in the film). Hyoid and larynx: from
    their medians. Wall: forward of its rearmost place (10th percentile), mean of the rows from 80 to 200 px, without the part that the neck's own movement explains."""
    from scipy.ndimage import median_filter; from film.overlay import OPEN; u = np.arange(70, 1664); W = O.W; r = (W['wy'] >= 80) & (W['wy'] <= 200); w = W['wall'][:, r].mean(1); S = median_filter(np.load(f'{DATA}/quality.npz')['spine'][:, :3], (5, 1)); D = np.c_[np.ones(len(S)), S]; c = np.linalg.lstsq(D[u], w[u], rcond=None)[0]; neck = 1 - (w - D @ c)[u].var() / w[u].var(); X = np.stack([.5 - OPEN, O.HYO['xy'][:, 0] / 28, -O.HYO['xy'][:, 1] / 28, -W['lar'][:, 1] / 28, (w - D @ c) / 28], 1); X = np.stack([median_filter(v, 5) for v in X.T], 1); X[:, 1:4] -= np.median(X[u, 1:4], 0); X[:, 4] -= np.percentile(X[u, 4], 10); return X, neck
def smooth(X, a, b, lam=2e-7):
    """Position, speed, and acceleration every 5 ms from frame a to b."""
    t = np.arange(a, b) / FPS; T = np.arange(t[0], t[-1], .005); S = [make_smoothing_spline(t, X[a:b, i], lam=lam) for i in range(N.NQ)]; return T, *(np.stack([s.derivative(k)(T) if k else s(T) for s in S], 1) for k in (0, 1, 2))
def run(T, x, v, acc):
    """Activations and the movement they give when the muscles are simulated."""
    f = N.need(x, v, acc); a = N.least(f); lead = np.vstack([a[3:], np.repeat(a[-1:], 3, 0)]); s = (jnp.array(x[0]), jnp.array(v[0]), jnp.array(a[0])); y = jax.lax.scan(lambda s, u: (lambda n: (n, n[0]))(N.step(s, u)), s, jnp.array(lead))[1]; return a, np.array(y)
if __name__ == '__main__':
    X, neck = tracks(); u = np.arange(70, 1664); out = dict(coordinates=N.COORD, movement_sd_mm=(10 * X[u].std(0)).round(2).tolist(), wall_movement_explained_by_the_neck=round(float(neck), 2)); act = {}; R = []
    for si in (0, 1): a, b = (int(q * FPS) - 48 for q in (SEG[si][0][1] - .25, SEG[si][-1][2] + .25)); T, x, v, c = smooth(X, a, b); A, y = run(T, x, v, c); r = (10 * np.sqrt(((y - x)[10:] ** 2).mean(0))).round(2).tolist(); act[f'sentence{si}_t'], act[f'sentence{si}'], act[f'sentence{si}_x'], act[f'sentence{si}_y'] = T + 48 / FPS, A, x, y; out[f'sentence {si + 1}'] = dict(error_mm=r, movement_sd_mm=(10 * x.std(0)).round(2).tolist(), share_at_limit=round(float((A > .98).mean()), 3))
    ph = {}
    for e_, l in zip(EV, LAG_S):
        n = e_['item'].replace("'", ''); g = lambda q, k: ph.setdefault(q, []).append(int(round((k * .001 - l) * FPS)) - 48); g(n[3] if len(n) > 3 or n[1] == 'ə' and len(n) > 3 else n[1], e_['t_v'])
        if n[1] == 'ə' and (e_.get('clo') or e_.get('nc')): g(n[2], (e_['clo'] + e_['burst']) / 2 if e_.get('clo') and e_.get('burst') else (e_['nc'] + e_['nr']) / 2)
    pat = {p: N.least(N.need(X[k], 0 * X[k], 0 * X[k])).mean(0) for p, k in ph.items()}; out['pattern by sound, percent'] = {p: {N.SH[i]: int(round(100 * v[i])) for i in np.argsort(-v)[:5] if v[i] > .02} for p, v in pat.items()}
    wid = np.nanmean([[(lambda r: r[:, 1] - r[:, 0])(N.ranges(N.need(X[k:k + 1], 0, 0)[0]))] for q in ph.values() for k in q[:2]], (0, 1)); out['open range of each activation at a fixed posture, percent'] = {s: int(round(100 * w)) for s, w in zip(N.SH, wid)}
    json.dump(out, open('results/neck_muscles.json', 'w'), indent=1, ensure_ascii=False); np.savez(f'{DATA}/neck.npz', X=X, **act); print(json.dumps(out, ensure_ascii=False))
