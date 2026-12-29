"""Pose of the lower jaw in every single frame, without smoothing over time, from the shadows of the lower teeth and the chin; then sharper
head and jaw layers and a remainder of the single frames. film/layers.py used a pose smoothed over 5 to 9 frames and combined frames, which
leaves tooth edges behind when the jaw moves quickly, and these edges hide the front of the tongue. jaw_exact.py pose | layers | remainder"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from film.layers import jaw_pose, SIZE, BOX; from scipy.ndimage import median_filter
C0 = np.array([300., 130.])          # rotation centre near the lower teeth
def mat(p, L0): c, s = np.cos(p[2]), np.sin(p[2]); R = np.array([[c, -s], [s, c]]); return np.c_[R, C0 + p[:2] - R @ C0].astype('f4')
def start():
    L, d, L0 = jaw_pose(); o = []
    for k in range(len(L)): c, s = np.cos(d[k]), np.sin(d[k]); R = np.array([[c, -s], [s, c]]); o.append(np.r_[R @ (C0 - L0) + L[k] - C0, d[k]])
    return np.array(o)
warp = lambda im, m, inv=0: cv2.warpAffine(im, m, SIZE, flags=cv2.INTER_LINEAR | (cv2.WARP_INVERSE_MAP if inv else 0), borderMode=cv2.BORDER_REPLICATE)
hp = lambda v: cv2.GaussianBlur(v, (0, 0), 1.) - cv2.GaussianBlur(v, (0, 0), 9.)
def mask(J):
    """Where the jaw layer has strong edges (teeth, chin), away from the lips and the hyoid."""
    g = np.hypot(cv2.Sobel(hp(J), cv2.CV_32F, 1, 0), cv2.Sobel(hp(J), cv2.CV_32F, 0, 1)); m = np.zeros_like(J); cv2.fillPoly(m, [np.array([(205, 84), (322, 84), (338, 92), (330, 190), (300, 205), (240, 175), (205, 130)])], 1.); return m * np.clip(g / np.percentile(g[m > 0], 90), 0, 1)
def pose_block(a):
    k0, k1, f = a; cv2.setNumThreads(1); Q = np.load(f); H, J, P = Q['H'], Q['J'], Q['p']; G = np.load(f'{DATA}/G.npy', mmap_mode='r'); Jh, M = hp(J), mask(J); out = []; X, Y = np.meshgrid(np.arange(480, dtype='f4'), np.arange(360, dtype='f4')); y0, y1, x0, x1 = 70, 215, 195, 350; b = (slice(y0, y1), slice(x0, x1))
    for k in range(k0, k1):
        d = hp(np.array(G[k]) - H); best = (np.inf, None)
        for s in {max(k - 1, 0), k, min(k + 1, len(P) - 1)}:
            p = P[s].copy()
            for it in range(12):
                m = mat(p, None); w, W = warp(Jh, m), warp(M, m); gx, gy = cv2.Sobel(w, cv2.CV_32F, 1, 0, scale=.125), cv2.Sobel(w, cv2.CV_32F, 0, 1, scale=.125); r = (d - w)[b]; r0 = r - np.median(r); wt = W[b] / (1 + (r0 / .035) ** 2); rx, ry = X[b] - C0[0] - p[0], Y[b] - C0[1] - p[1]; A = np.stack([-gx[b], -gy[b], -(-gx[b] * ry + gy[b] * rx), np.ones_like(rx) * .02]).reshape(4, -1); q = np.linalg.solve((A * wt.ravel()) @ A.T + np.diag([1e-3, 1e-3, 3., 1e-3]), (A * wt.ravel()) @ r.ravel()); p = p + np.clip(q[:3], [-2, -2, -.02], [2, 2, .02])
                if np.abs(q[:2]).max() < .01: break
            c = (W[b] * np.log1p((r0 / .035) ** 2)).sum() / W[b].sum()
            if c < best[0]: best = (c, p)
        out.append(np.r_[best[1], best[0]])
    return np.array(out)
def rem_block(a):
    k0, k1 = a; cv2.setNumThreads(1); Q = np.load(f'{DATA}/jaw_exact.npz'); G = np.load(f'{DATA}/G.npy', mmap_mode='r'); R = np.load(f'{DATA}/single.npy', mmap_mode='r+'); x0, y0, x1, y1 = BOX
    for k in range(k0, k1): r = np.array(G[k]) - Q['H'] - warp(Q['J'], mat(Q['p'][k], None)); r = r[y0:y1, x0:x1]; R[k] = r - np.median(r[40:200, 60:220])
def fast(P):
    """Speed of the jaw (pixels per frame), to pick frames for the layers."""
    return np.hypot(*np.gradient(median_filter(P[:, :2], (3, 1)), axis=0).T)
if __name__ == '__main__':
    from multiprocessing import get_context
    G = np.load(f'{DATA}/G.npy', mmap_mode='r'); N = len(G); bl = np.linspace(0, N, 25).astype(int); B = list(zip(bl[:-1], bl[1:])); f = f'{DATA}/jaw_exact.npz'
    with get_context('spawn').Pool(4) as pool:
        if sys.argv[1] == 'pose':
            Q = np.load(f'{DATA}/layers.npz'); P = start()
            C = np.array(jaw_pose()[2]); m0 = None; np.savez(f, H=Q['H'], J=Q['J'], p=P, cost=np.zeros(N)); q = np.concatenate(pool.map(pose_block, [(a, b, f) for a, b in B], chunksize=1)); print('moved from the smoothed pose, px: median, 90%, 99%', np.percentile(np.hypot(*(q[:, :2] - P[:, :2]).T), [50, 90, 99]).round(2), 'cost', np.percentile(q[:, 3], [10, 50, 90]).round(3)); np.savez(f, H=Q['H'], J=Q['J'], p=q[:, :3], cost=q[:, 3], p_smooth=P)
        elif sys.argv[1] == 'layers':
            Q = np.load(f); P, c = Q['p'], Q['cost']; w = np.load(f'{DATA}/quality.npz')['w']; ok = np.where((c < np.percentile(c, 80)) & (w > .5) & (fast(P) < 3) & (np.arange(N) > 60))[0]; fr = ok[np.linspace(0, len(ok) - 1, 300).astype(int)]; F = np.stack([cv2.GaussianBlur(np.array(G[k]), (0, 0), .5) for k in fr]); H, J = Q['H'], Q['J']; M = [mat(P[k], None) for k in fr]
            for it in range(6):
                g = (lambda q: np.median(q, 0)) if it % 2 else (lambda q: q.mean(0)); J = g(np.stack([warp(a - H, m, 1) for a, m in zip(F, M)])); H = g(F - np.stack([warp(J, m) for m in M]))
            np.savez(f, H=H.astype('f4'), J=J.astype('f4'), p=P, cost=c, p_smooth=Q['p_smooth']); print('layers done')
        else: np.lib.format.open_memmap(f'{DATA}/single.npy', 'w+', 'f4', (N, BOX[3] - BOX[1], BOX[2] - BOX[0])).flush(); pool.map(rem_block, B, chunksize=1); print('remainder done')
