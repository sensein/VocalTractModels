"""Edges found by local thresholds. Along each ray the picture is compared with its own surroundings: the darkest level just outside a point and
the typical level just inside it. An edge is where the picture crosses a set share of that step, for three shares at once. The size of the step is judged against the
grain of the film, not against a fixed value, so a thin, dim part of the lip counts as much as a thick one. A point with a second, fainter edge
closely outside it gives way to that edge. Every ray keeps several candidates; the choice among them is left to continuity along the contour and over time."""
import numpy as np; from scipy.ndimage import minimum_filter1d, maximum_filter1d, uniform_filter1d
SHARE = (.35, .5, .65)
def evidence(P, inside=6, outside=8, noise=.012, out=0., reach=12, shares=SHARE):
    """P: log brightness (rays, positions), positions one pixel apart and growing outward. Returns evidence (0 to 1), same shape."""
    n = P.shape[1]; pad = np.pad(P, ((0, 0), (inside, outside)), mode='edge'); a = np.min([pad[:, inside + d:inside + d + n] for d in range(1, outside + 1)], 0); hi = np.mean([pad[:, inside - d:inside - d + n] for d in range(2, inside + 1)], 0); c = hi - a
    near = np.mean([np.exp(-.5 * ((P - a - f * c) / (.13 * np.maximum(c, 1e-3))) ** 2) for f in shares], 0); s = 1 / (1 + np.exp(-(c / noise - 4.))); fall = (np.pad(P, ((0, 0), (1, 1)), mode='edge')[:, :-2] - np.pad(P, ((0, 0), (1, 1)), mode='edge')[:, 2:]) > 0
    e = near * s * fall; e = uniform_filter1d(e, 3, axis=1) * 1.6
    if np.any(out): q = np.pad(e, ((0, 0), (0, reach)))[:, :]; far = np.max([q[:, d:d + n] for d in range(4, reach)], 0); e = e * (1 - np.asarray(out)[:, None] * np.clip(far * 1.4, 0, 1))
    return np.clip(e, 0, 1)
