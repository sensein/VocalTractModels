"""Rear pharyngeal wall (nasopharynx to the entrance of the esophagus) and larynx, in head coordinates. The velum is in track_velum_shape.py.

Wall: brightness falls from the wall to the airway, row by row, near the place that the tracked vertebrae predict. Larynx: the pattern around the top of the arytenoids and the space in front of them, followed as one piece;
the folds themselves are not resolved, so the glottis is placed a fixed distance below."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.curves import *; import cv2; from scipy.ndimage import gaussian_filter, gaussian_filter1d
S0 = 48
def frames(y0, y1, x0, x1, s=1.): G = np.load(f'{DATA}/steady.npy', mmap_mode='r'); V = np.array(G[:, y0:y1, x0:x1], 'f4'); return np.stack([gaussian_filter(v, s) for v in V])
WY = np.arange(14, 290, 4); WX = np.arange(84, 128)
def wall():
    V = frames(8, 296, 70, 142, (1.5, 1.)); V = gaussian_filter1d(V, .7, axis=0); c = np.cumsum(np.pad(V, ((0, 0), (0, 0), (1, 0))), 2); k = 5; i = WX - 70; E = ((c[..., i] - c[..., i - k]) - (c[..., i + k] - c[..., i])) / k; E = np.stack([E[:, y - 8 - 2:y - 8 + 3].mean(1) for y in WY], 1); E = np.tanh(E / .04)
    # soft tissue in front of the vertebrae is gray, so the edge must have air, not gray, on its open side
    o = (c[..., i + 1 + k] - c[..., i + 1]) / k; o, z = [np.stack([q[:, y - 8 - 2:y - 8 + 3].mean(1) for y in WY], 1) for q in (o, V)]; lo, hi = np.percentile(z[..., 25:62], 4, axis=2)[..., None], np.percentile(z[..., 12:36], 85, axis=2)[..., None]; E = E - 1.2 * np.clip((o - lo) / np.maximum(hi - lo, .05) - .3, 0, .6)
    m = np.interp(WY, [14, 45, 75, 100, 140, 215, 250, 290], [95, 96, 101, 106, 107, 104, 103, 106]); p, e = trace(E - .012 * np.maximum(np.abs(WX[None] - m[:, None]) - 6, 0)[None] ** 2, (.01, .02, .04), pen=.12, cap=2., width=9); p = WX[0] + p
    # the wall lies on the spine: predict each row from the shift and rotation of the vertebrae (film/steady.py), then look for the edge close to that
    q = np.load(f'{DATA}/quality.npz'); S, w = q['spine'], q['w']; S = median_filter(S[:, :3], (5, 1)); X = np.c_[np.ones(len(S)), S]
    for it in range(3):
        M = np.zeros_like(p)
        for j in range(len(WY)):
            g = w * np.clip(e[:, j], .05, 1) ** 2; r = np.zeros(len(p))
            for _ in range(5): h = g / (1 + (r / 1.5) ** 2) + 1e-6; c = np.linalg.solve((X * h[:, None]).T @ X + np.diag([1e-3, 5., 5., 5.]), (X * h[:, None]).T @ p[:, j]); r = p[:, j] - X @ c
            M[:, j] = X @ c
        M = gaussian_filter1d(M, 1.5, axis=1); p, e = trace(E - .03 * np.maximum(np.abs(WX[None, None] - M[..., None]) - 1.5, 0) ** 2, (.01, .02, .04), pen=.12, cap=2., width=5); p = WX[0] + p
    v = np.clip(e, 0, 1) ** 2 * w[:, None]; D = gaussian_filter1d((p - M) * v, 1.5, axis=0) / (gaussian_filter1d(v, 1.5, axis=0) + .15); D = gaussian_filter1d(D, 1., axis=1); print('wall against the spine: sd of the shift explained', M.std(0).mean().round(2), 'px, left over', D.std(0).mean().round(2)); return M + D, e
LB = (112, 236, 182, 326); DX, DY = np.arange(-24, 25, 2), np.arange(-28, 29, 1)
def larynx():
    x0, y0, x1, y1 = LB; mx, my = 24, 28; V = frames(y0 - my, y1 + my, x0 - mx, x1 + mx, 1.3); V = V - np.stack([gaussian_filter(v, 14) for v in V]); V = V - V.mean(0) * .5; N = len(V); C = np.array([(a, b) for b in DY for a in DX], float); h, w = y1 - y0, x1 - x0
    T = V[1200 // 1:][:0]; off = np.zeros((N, 2), int)
    for it in range(4):
        A = np.stack([V[t, my + off[t, 1]:my + off[t, 1] + h, mx + off[t, 0]:mx + off[t, 0] + w] for t in range(N)]); T = A.mean(0) if it else np.median(A, 0); S = np.stack([cv2.matchTemplate(v.astype('f4'), T.astype('f4'), cv2.TM_CCOEFF_NORMED) for v in V]); ix = (C[:, 1] + my).astype(int), (C[:, 0] + mx).astype(int); S = S[:, ix[0], ix[1]]; p = viterbi(12 * S, C, .10); new = C[p].astype(int); new = new - np.round(np.median(new, 0)).astype(int); new = np.clip(new // 1, [DX[0], DY[0]], [DX[-1], DY[-1]]).astype(int); print('larynx pass', it, 'match', S[np.arange(N), p].mean().round(3), 'range', np.percentile(new, [2, 98], axis=0).tolist()); off = new
    return uniform_filter1d(off.astype(float), 3, axis=0), S[np.arange(N), p], T
if __name__ == '__main__':
    w, we = wall(); l, le, T = larynx(); np.savez(f'{DATA}/airway.npz', wall=w.astype('f4'), wall_e=we.astype('f4'), wy=WY, lar=l.astype('f4'), lar_e=le.astype('f4'), T=T)
    print('wall', dict(zip(WY[::6].tolist(), np.median(w, 0)[::6].round(1).tolist())), 'edge', np.median(we, 0)[::6].round(2).tolist())
    S = np.load(f'{DATA}/soft.npz'); hy = median_filter(S['hy'][:, 1], 5); print('larynx height against hyoid height r', np.corrcoef(l[:, 1], hy)[0, 1].round(2), 'slope', np.polyfit(hy, l[:, 1], 1)[0].round(2), 'sd px', l[:, 1].std().round(1), hy.std().round(1))
