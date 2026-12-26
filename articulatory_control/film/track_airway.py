"""Rear pharyngeal wall (nasopharynx to the entrance of the esophagus), velum, and larynx, in head coordinates.

Wall: brightness falls from the wall to the airway, row by row. Velum: a bright band between the airway behind it and the space above the
tongue, row by row. Larynx: the pattern around the top of the arytenoids and the space in front of them, followed as one piece;
the folds themselves are not resolved, so the glottis is placed a fixed distance below."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.curves import *; import cv2; from scipy.ndimage import gaussian_filter, gaussian_filter1d
S0 = 48
def frames(y0, y1, x0, x1, s=1.): G = np.load(f'{DATA}/G.npy', mmap_mode='r'); V = np.array(G[:, y0:y1, x0:x1], 'f4'); return np.stack([gaussian_filter(v, s) for v in V])
WY = np.arange(14, 290, 4); WX = np.arange(84, 128)
def wall():
    V = frames(8, 296, 70, 142, (1.5, 1.)); V = gaussian_filter1d(V, .7, axis=0); c = np.cumsum(np.pad(V, ((0, 0), (0, 0), (1, 0))), 2); k = 5; i = WX - 70; E = ((c[..., i] - c[..., i - k]) - (c[..., i + k] - c[..., i])) / k; E = np.stack([E[:, y - 8 - 2:y - 8 + 3].mean(1) for y in WY], 1); E = np.tanh(E / .04)
    m = np.interp(WY, [14, 45, 75, 100, 140, 215, 250, 290], [94, 95, 102, 106, 109, 109, 112, 117]); E = E - .012 * np.maximum(np.abs(WX[None] - m[:, None]) - 4, 0)[None] ** 2; p, e = trace(E, (.01, .02, .04), pen=.12, cap=2., width=9); return uniform_filter1d(uniform_filter1d(WX[0] + p, 3, axis=1), 5, axis=0), e
VY = np.arange(42, 118, 3); VX = np.arange(104, 142)
def velum(W):
    V = frames(36, 124, 84, 164, (1.2, 1.)); V = gaussian_filter1d(V, .7, axis=0); i = VX - 84; m = lambda a, b: np.mean([V[..., i + j] for j in range(a, b)], 0); E = m(-4, 5) - .5 * (m(-13, -7) + m(8, 14)); E = np.stack([E[:, y - 36 - 1:y - 36 + 2].mean(1) for y in VY], 1); E = np.tanh(E / .035)
    n = np.interp(VY, [42, 60, 80, 100, 117], [118, 119, 122, 126, 128]); E = E - .012 * np.maximum(np.abs(VX[None] - n[:, None]) - 6, 0)[None] ** 2; w = np.stack([np.interp(VY, WY, q) for q in W]); E = E - .05 * np.maximum(w[..., None] + 6 - VX, 0) ** 2; p, e = trace(E, (.004, .01, .02), pen=.10, cap=2.); return uniform_filter1d(uniform_filter1d(VX[0] + p, 3, axis=1), 3, axis=0), e
LB = (112, 236, 182, 326); DX, DY = np.arange(-24, 25, 2), np.arange(-28, 29, 1)
def larynx():
    x0, y0, x1, y1 = LB; mx, my = 24, 28; V = frames(y0 - my, y1 + my, x0 - mx, x1 + mx, 1.3); V = V - np.stack([gaussian_filter(v, 14) for v in V]); V = V - V.mean(0) * .5; N = len(V); C = np.array([(a, b) for b in DY for a in DX], float); h, w = y1 - y0, x1 - x0
    T = V[1200 // 1:][:0]; off = np.zeros((N, 2), int)
    for it in range(4):
        A = np.stack([V[t, my + off[t, 1]:my + off[t, 1] + h, mx + off[t, 0]:mx + off[t, 0] + w] for t in range(N)]); T = A.mean(0) if it else np.median(A, 0); S = np.stack([cv2.matchTemplate(v.astype('f4'), T.astype('f4'), cv2.TM_CCOEFF_NORMED) for v in V]); ix = (C[:, 1] + my).astype(int), (C[:, 0] + mx).astype(int); S = S[:, ix[0], ix[1]]; p = viterbi(12 * S, C, .10); new = C[p].astype(int); new = new - np.round(np.median(new, 0)).astype(int); new = np.clip(new // 1, [DX[0], DY[0]], [DX[-1], DY[-1]]).astype(int); print('larynx pass', it, 'match', S[np.arange(N), p].mean().round(3), 'range', np.percentile(new, [2, 98], axis=0).tolist()); off = new
    return uniform_filter1d(off.astype(float), 3, axis=0), S[np.arange(N), p], T
if __name__ == '__main__':
    w, we = wall(); v, ve = velum(w); l, le, T = larynx(); np.savez(f'{DATA}/airway.npz', wall=w.astype('f4'), wall_e=we.astype('f4'), wy=WY, vel=v.astype('f4'), vel_e=ve.astype('f4'), vy=VY, lar=l.astype('f4'), lar_e=le.astype('f4'), T=T)
    print('wall', dict(zip(WY[::6].tolist(), np.median(w, 0)[::6].round(1).tolist())), 'edge', np.median(we, 0)[::6].round(2).tolist()); print('velum', np.median(v, 0)[::4].round(1).tolist(), 'edge', np.median(ve, 0)[::4].round(2).tolist())
    S = np.load(f'{DATA}/soft.npz'); hy = median_filter(S['hy'][:, 1], 5); print('larynx height against hyoid height r', np.corrcoef(l[:, 1], hy)[0, 1].round(2), 'slope', np.polyfit(hy, l[:, 1], 1)[0].round(2), 'sd px', l[:, 1].std().round(1), hy.std().round(1))
