"""How many control points does the tongue contour need, and where? Cubic splines with one set of knots for all frames, along the contour's own
points (the tip is always the same point). Knots are placed by the data: starting from none, each new knot goes where it lowers the error most, on four
fifths of the film, weighted by certainty, and the last fifth (blocks of 2 s) gives the error. Compared with evenly spaced knots, and with weighted
control points (NURBS, one set of weights for all frames). Writes results/tongue_spline.json and the simplified contours."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.reduce_tongue import *; from film.mark_sets import closure_frames; from scipy.interpolate import BSpline; from scipy.optimize import minimize
import film.outline as O; from film.contour import whole; P, sd, RS = whole(); TIP = 39; # 40 points from the root to the tip, 15 down the underside; the tip is point 39 in every frame
N, NN = P.shape[:2]; use = np.zeros(N, bool); use[70:N - 8] = True; clo = np.isin(np.arange(N), closure_frames()) & use
S = np.r_[0, np.cumsum(np.hypot(*np.diff(np.median(P[use], 0), axis=0).T))]; FINE = np.linspace(0, S[-1], 161)          # the median contour's length gives one parameter for all frames
def basis(t, s=S): k = np.r_[[0.] * 4, np.sort(t), [S[-1]] * 4]; return BSpline.design_matrix(np.clip(s, 0, S[-1] - 1e-9), k, 3).toarray()
def fit(t, i, w, r=None):
    """Control points of frames i. r: weights of the control points (NURBS)."""
    A = basis(t); A = A if r is None else A * r / (A * r).sum(1, keepdims=True); W = 1 / (w[i] ** 2 + .5); H = np.einsum('na,kn,nb->kab', A, W, A) + 1e-6 * np.eye(A.shape[1]); return A, np.linalg.solve(H, np.einsum('na,kn,knd->kad', A, W, P[i]))
def err(t, i, r=None): A, C = fit(t, i, sd, r); return np.hypot(*(np.einsum('na,kad->knd', A, C) - P[i]).transpose(2, 0, 1)) / 2.8
def cost(t, i): e = err(t, i); w = 1 / (sd[i] ** 2 + 2.); return ((e ** 2 * w).sum() / w.sum()) ** .5
if __name__ == '__main__':
    fr = np.where(use)[0]; te = fr[(fr // 60) % 5 == 0]; c = np.where(clo)[0]; tr = np.r_[fr[(fr // 60) % 5 != 0][::6], np.setdiff1d(c, te)]; cand = np.linspace(0, S[-1], 60)[2:-2]; out = dict(length_mm=round(S[-1] / 2.8, 1), tip_mm=round(S[39] / 2.8, 1)); q = lambda e: np.percentile(e, [50, 90, 99]).round(2).tolist(); rep = {}
    for corner in (False, True):          # with a corner, three knots stand at the tip, and the slope may jump there
        T = [S[TIP]] * 3 if corner else []
        for m in range(8 if corner else 5, 15):
            best = min(cand, key=lambda a: cost(np.r_[T, a], tr)); T = list(np.r_[T, best])
            for _ in range(2):
                for j in range(3 if corner else 0, len(T)): T[j] = min([T[j]] + [T[j] + d for d in (-12, -6, -3, 3, 6, 12) if 3 < T[j] + d < S[-1] - 3], key=lambda a: cost(np.r_[T[:j], a, T[j + 1:]], tr))
            ev = np.linspace(0, S[-1], m - 2)[1:-1]; E, ce = err(T, te), err(T, np.intersect1d(te, c)); seen = RS[te]; r = dict(knots_mm_from_root=(np.sort(T) / 2.8).round(0).tolist(), all=q(E), upper=q(E[:, :40]), seen=q(E[seen]), closures_blade_and_tip=q(ce[:, 20:]))
            if not corner:
                r.update(even=q(err(ev, te)), even_closures_blade_and_tip=q(err(ev, np.intersect1d(te, c))[:, 20:]))
                if m in (8, 10): f = lambda x: (err(T, tr, np.exp(np.r_[0, x])) ** 2 / (sd[tr] ** 2 + 2.)).sum(); x = minimize(f, np.zeros(m - 1), method='Powell', options=dict(maxiter=1, maxfev=150)).x; r['with_weights'] = q(err(T, te, np.exp(np.r_[0, x]))); r['with_weights_closures'] = q(err(T, np.intersect1d(te, c), np.exp(np.r_[0, x]))[:, 20:])
            rep[f'{m}, corner' if corner else str(m)] = r; print(m, 'corner' if corner else '', r, flush=True)
    json.dump(dict(out, points=rep), open('results/tongue_spline.json', 'w'), indent=1)
