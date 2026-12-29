"""The underside of the tongue: from the tip down and back toward the root of the genioglossus.

The tip is the foremost point of the upper surface. Below it the front border of the tissue runs down and back, behind the lower incisors, to the floor
of the mouth. It is followed row by row as the place where the brightness above the level of air falls from tissue to the space in front of it.
No part of the tongue may lie inside the lower teeth or the chin (behind).
The genioglossus starts at the mental spine, a bright knob on the inner side of the chin that is clear in the average of all frames aligned on the
jaw (results within about 1.5 mm). It moves with the jaw. Where no edge shows, the line is drawn toward the mental spine and counts as inferred.
Writes DATA/underside.npz: line (frames, 16 points), seen (0 or 1), se (px), spine (px), inner side of the chin."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from scipy.ndimage import map_coordinates, median_filter
from film.layers import jaw_pose, jaw_to_head
SPINE = np.array([270., 178.]); CHIN = np.array([[301, 104], [298, 115], [292, 125], [287, 135], [283, 148], [279, 160], [272, 170], [270, 178]], float)          # mental spine and inner side of the front teeth and chin, px, in the picture aligned on the jaw
INNER = np.vstack([[[322, 73], [314, 83], [305, 96]], CHIN[1:]]).astype(float)          # the inner side of the lower incisors and chin, from the edge of the teeth down
_P = None
def carry(P, k):
    """Points on the jaw in frame k."""
    global _P
    if _P is None: _P = jaw_pose()
    M = np.vstack([jaw_to_head(k, _P), [0, 0, 1]]); P = np.atleast_2d(P); return (M @ np.c_[P, np.ones(len(P))].T).T[:, :2]
def behind(P, k):
    """Points of the tongue kept behind the lower teeth and the chin (above the edge of the teeth they are free). Returns the points and how far each was moved, px."""
    c = carry(INNER, k); P = np.array(P, float); lim = np.interp(P[:, 1], c[:, 1], c[:, 0], left=1e3); m = np.maximum(P[:, 0] - lim, 0.); P[:, 0] -= m; return P, m
def follow(E, bend, start, w0):
    """Best column in every row; the step between rows may change at a cost. E (rows, columns): evidence."""
    n, m = E.shape; d = np.arange(-3, 3); C = E[0] - w0 * (np.arange(m) - start) ** 2; B = np.zeros((n, m), int)
    for i in range(1, n):
        Q = np.full((len(d), m), -1e9)
        for q, j in enumerate(d): a = np.arange(m) - j; ok = (a >= 0) & (a < m); Q[q, ok] = C[a[ok]] - bend * (j + .55) ** 2          # half a pixel back per row is the usual slope toward the mental spine
        b = Q.argmax(0); C = Q[b, np.arange(m)] + E[i]; B[i] = d[b]
    p = np.zeros(n, int); p[-1] = C.argmax()
    for i in range(n - 1, 0, -1): p[i - 1] = p[i] - B[i, p[i]]
    return p
def edge(D, S, tip, chin, x0=240, x1=330):
    """Border of the tissue below the tip in one picture of brightness above air (D), known where S. Returns points one row apart, and the step of brightness there."""
    y = np.arange(int(round(tip[1])) + 1, max(int(chin[2, 1]) + 22, int(round(tip[1])) + 12)); x = np.arange(x0, x1); g = cv2.GaussianBlur(D.astype('f4'), (0, 0), 1.2); L = np.stack([g[y][:, x - 90 - s] for s in (2, 4, 6)], 0).mean(0); R = np.stack([g[y][:, x - 90 + s] for s in (2, 4, 6)], 0).mean(0); known = np.stack([S[y][:, x - 90 + s] for s in (-5, 0, 5)], 0).min(0); st = np.where(known > .5, L - R, 0.); c = np.interp(y, chin[:, 1], chin[:, 0], left=1e3)
    E = np.clip(st, -.05, .15) * 14 - 4. * np.clip(x[None] - c[:, None] + .5, 0, None); p = follow(E, .35, tip[0] - x0, .15); return np.c_[x[p], y].astype(float), st[np.arange(len(y)), p], known[np.arange(len(y)), p]
def trace(tips):
    from film.tip_motion import above_air; import jax; N = len(tips); Z = np.load(f'{DATA}/air.npz'); S = cv2.GaussianBlur(Z['seen'].astype('f4'), (0, 0), 1.); out, sn, se, sp = np.zeros((N, 16, 2)), np.zeros((N, 16)), np.zeros((N, 16)), np.zeros((N, 2)); D = above_air(np.arange(N)); D = (np.roll(D, 1, 0) + 2 * D + np.roll(D, -1, 0)) / 4
    for k in range(N):
        t = behind(tips[k:k + 1], k)[0][0]; g = carry(SPINE, k)[0]; sp[k] = g; P, st, kn = edge(D[k], S, t, carry(INNER, k)); ok = (st > .035) & (kn > .5); ok = median_filter(ok.astype(int), 5) > 0; last = np.where(ok)[0]; n = last[-1] + 1 if len(last) > 3 else 0; P, ok, st = P[:n], ok[:n], st[:n]
        if n > 6: q = P[:, 1] - t[1]; w = np.where(ok, 1., .2)[:, None]; A = np.stack([q ** i / 30. ** i for i in range(1, 4 if n > 20 else 3)], 1); c = np.linalg.solve((A * w).T @ (A * w) + np.diag([.02, .3, 1.][:A.shape[1]]), (A * w).T @ ((P[:, 0] - t[0]) * w[:, 0])); P = np.c_[t[0] + A @ c, P[:, 1]]          # a smooth line through the rows that starts at the tip
        L = np.vstack([t[None], P]); v = np.r_[1., ok]; u = np.r_[0, np.cumsum(np.hypot(*np.diff(L, axis=0).T))]; e = np.r_[1.5, np.where(ok, 2.2, 6.)]
        if u[-1] < 45: d = g - L[-1]; r = (45 - u[-1]) / np.hypot(*d); L = np.vstack([L, L[-1] + r * d]); v = np.r_[v, 0.]; e = np.r_[e, 8.]; u = np.r_[u, 45.]
        s = np.linspace(0, min(u[-1], 60.), 16); out[k] = behind(np.c_[np.interp(s, u, L[:, 0]), np.interp(s, u, L[:, 1])], k)[0]; sn[k] = np.interp(s, u, v) > .5; se[k] = np.interp(s, u, e)
    r = out - out[:, :1]; r = np.concatenate([r[:1], r, r[-1:]]); out = out[:, :1] + .25 * r[:-2] + .5 * r[1:-1] + .25 * r[2:]; return np.stack([behind(q, k)[0] for k, q in enumerate(out)]), sn, se, sp          # the shape below the tip changes slowly; the tip keeps its place in the frame
if __name__ == '__main__':
    P = np.load(f'{DATA}/tongue_free_all.npz')['P']; i = 24 + P[:, 24:, 0].argmax(1); tips = np.stack([behind(P[k, i[k]][None], k)[0][0] for k in range(len(P))]); L, sn, se, sp = trace(tips); np.savez(f'{DATA}/underside.npz', line=L, seen=sn, se=se, spine=sp, tip=tips); d = L[:, 12] - L[:, 0]; g = sp - L[:, 0]; a = lambda v: np.degrees(np.arctan2(v[:, 1], -v[:, 0])); print('share seen by point', sn.mean(0).round(2)); print('direction, degrees below the horizontal, toward the back: underside', np.percentile(a(d), [10, 50, 90]).round(0), 'line from the tip to the mental spine', np.percentile(a(g), [10, 50, 90]).round(0))
    import json; M = json.load(open('film/marks/tongue_free.json'))['frames']; E = []
    for f, m in M.items():
        k = int(f) - 48; q = np.array(m['line']); j = int(q[:, 0].argmax()); q = q[j:m['tip'] + 1]; R = L[k]; fine = np.stack([np.interp(np.linspace(0, 15, 300), np.arange(16), R[:, i]) for i in (0, 1)], 1); E += [np.hypot(*(fine - p).T).min() / 2.8 for p in q]
    print('distance from the marked front edge, foremost point to lowest corner, mm', np.percentile(E, [50, 90]).round(2), len(E))
