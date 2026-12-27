"""The whole tongue contour with the same points in every frame: 40 evenly spaced from the root over the blade to the tip, then 15 down the underside
toward the mental spine. The tip, a corner, is always point 39."""
import numpy as np; import film.outline as O
def even(P, n): q = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; u = np.linspace(0, q[-1], n); return np.stack([np.interp(u, q, P[:, i]) for i in (0, 1)], 1)
def whole():
    """Points (frames, 55, 2), standard error (px), and whether an edge was seen."""
    N = len(O.TP); up = lambda a, k: np.interp(np.linspace(0, O.NT[k] - 1, 40), np.arange(O.NT[k]), a[k][:O.NT[k]]); return np.stack([np.vstack([even(O.TP[k][:O.NT[k]], 40), O.UNDER[k][1:]]) for k in range(N)]), np.stack([np.r_[up(O.TSE, k), O.UNDER_SE[k][1:]] for k in range(N)]), np.stack([np.r_[up(O.EDGE.astype(float), k) > .5, O.UNDER_SEEN[k][1:]] for k in range(N)])
