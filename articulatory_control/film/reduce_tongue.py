"""The simplest description of the traced tongue contours. Every contour has the same 46 uneven points (film/free_contour.py). They are taken relative
to the jaw, and described by the jaw's position plus a few shape components. The components are learned on most of the film and tested on parts
left out (blocks of 2 s). The number is chosen by the left-out error, and checked separately in closures of /t d n s z/ and in fast movements,
because a fit to all frames can lose rare shapes. A second count: how many control points a spline needs, evenly or unevenly spaced."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.free_contour import *; from film.free_contour import NB
def dist_to(A, B):
    """Distance of the points of line A from line B, mm."""
    return error(B, A) / 2.8
def jaw_frame(P, k, inv=False):
    """Points moved to the jaw's position in frame 100 (or back)."""
    from film.jaw_exact import mat; global JP
    if 'JP' not in globals(): JP = np.load(f'{DATA}/jaw_exact.npz')['p']
    h = lambda j: np.vstack([mat(JP[j], None)[:2], [0, 0, 1]]); M = h(k) @ np.linalg.inv(h(52)); M = M if inv else np.linalg.inv(M); return (M @ np.c_[P, np.ones(len(P))].T).T[:, :2]
def weights(sd): return 1 / np.sqrt(np.median(sd, 0) ** 2 + 1.)
if __name__ == '__main__':
    from scipy.interpolate import make_lsq_spline; import sys as _s; Z = np.load(f'{DATA}/tongue_free_all.npz'); P, sd, mo = Z['P'], Z['sd'], Z['motion']; N = len(P); use = np.zeros(N, bool); use[70:N - 8] = True; out = {}
    from film.mark_sets import closure_frames; clo = np.isin(np.arange(N), closure_frames()); fast = np.zeros(N, bool); d = np.r_[0, np.abs(np.diff(P[:, 24:40], axis=0)).max((1, 2))]; fast[d > 2.8 * 1.5] = True; print('frames', use.sum(), 'closures', (clo & use).sum(), 'fast', (fast & use).sum())
    for ref in ('skull', 'jaw'):
        Y = (P if ref == 'skull' else np.stack([jaw_frame(P[k], k) for k in range(N)])).reshape(N, -1); w = np.repeat(weights(sd[..., 0]), 2)
        for nm in (2, 3, 4, 5, 6, 8, 10, 14):
            e = np.zeros((N, P.shape[1])); R = np.zeros_like(Y)
            for f in range(5):
                te = (np.arange(N) // 60) % 5 == f; tr = use & ~te; mu = Y[tr].mean(0); B = np.linalg.svd((Y[tr] - mu) * w, full_matrices=False)[2][:nm]; R[te] = ((Y[te] - mu) * w @ B.T) @ B / w + mu
            Q = R.reshape(P.shape); Yp = Y.reshape(P.shape); s = np.where(use)[0][::2]; E = {k: dist_to(Yp[k], Q[k]) for k in s}; g = lambda c: np.percentile(np.concatenate([E[k] for k in s if c[k]]), [50, 90]).round(2).tolist(); tip = lambda c: np.percentile(np.concatenate([E[k][30:] for k in s if c[k]]), [50, 90]).round(2).tolist(); a, b = np.diff(Yp, axis=0)[:, 24:40], np.diff(Q, axis=0)[:, 24:40]; big = (np.hypot(*a.transpose(2, 0, 1)) > 5.6) & use[1:, None]; out[f'{ref} {nm}'] = dict(all=g(use), closures=g(clo), blade_and_tip_in_closures=tip(clo), fast=g(fast), kept=round(float((a[big] * b[big]).sum() / (a[big] ** 2).sum()), 2)); print(ref, nm, out[f'{ref} {nm}'], flush=True)
    s = np.where(use)[0][::9]
    for kind in ('even', 'uneven'):
        for m in (6, 8, 10, 12, 16, 20):
            E = []
            for k in s:
                C = resample(P[k], 1.); q = np.r_[0, np.cumsum(np.hypot(*np.diff(C, axis=0).T))]; i = int(np.argmax(C[:, 0] - .25 * C[:, 1])); T, L = q[i], q[-1]; inner = m - 4
                if kind == 'even': t = np.linspace(0, L, inner + 2)[1:-1]
                else: j = max(int(round(inner * .4)), 1); t = np.r_[np.linspace(0, T - 45, j + 1)[1:], T - 45 + (L - T + 45) * np.linspace(0, 1, inner - j + 2)[1:-1]]
                E.append(dist_to(C[::3], make_lsq_spline(q, C, np.r_[[0] * 4, t, [L] * 4], 3)(np.linspace(0, L, 300))))
            E = np.concatenate(E); out[f'spline {kind} {m}'] = np.percentile(E, [50, 90, 99]).round(2).tolist(); print('spline,', kind, m, 'control points', out[f'spline {kind} {m}'], flush=True)
    json.dump(out, open('results/tongue_reduced.json', 'w'), indent=1)
