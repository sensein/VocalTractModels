"""Clearer pictures from neighboring frames, before tracing.

1. Spine: each head-aligned frame's vertebrae are matched to their average (shift and rotation), which gives neck motion.
2. Quality: noise, scratches, contrast, and difference from the neighbors, one weight per frame.
3. Each frame is averaged with up to three frames on either side after they are moved onto it along their optical flow. A neighbor counts only where
   it agrees with the frame itself, pixel by pixel, so that quick closures and openings are not averaged away."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from scipy.ndimage import median_filter
SP = (18, 100, 98, 292); K = 3
def spine_block(a):
    cv2.setNumThreads(1); G = np.load(f'{DATA}/G.npy', mmap_mode='r'); T = np.load(f'{DATA}/spine_ref.npy'); x0, y0, x1, y1 = SP; o = []; hp = lambda v: v - cv2.GaussianBlur(v, (0, 0), 12)
    for k in range(*a):
        im = hp(cv2.GaussianBlur(np.array(G[k]), (0, 0), 1.2)); W = np.eye(2, 3, dtype='f4')
        try: c, W = cv2.findTransformECC(T, im[y0 - 10:y1 + 10, max(x0 - 10, 0):x1 + 6], np.array([[1, 0, x0 - max(x0 - 10, 0)], [0, 1, 10]], 'f4'), cv2.MOTION_EUCLIDEAN, (3, 60, 1e-5), None, 5)
        except cv2.error: c = 0.
        o.append([W[0, 2] - (x0 - max(x0 - 10, 0)), W[1, 2] - 10, np.degrees(np.arctan2(W[1, 0], W[0, 0])), c])
    return np.array(o)
def quality():
    """Noise (sd of the fine grain), scratches (share of very sharp bright or dark points), contrast, and blur, as one weight in 0 to 1."""
    G = np.load(f'{DATA}/G.npy', mmap_mode='r'); q = []
    for k in range(len(G)): v = np.array(G[k][20:300, 20:420]); f = v - cv2.medianBlur(v, 5); s = 1.48 * np.median(np.abs(f)); q.append([s, (np.abs(f) > .06).mean(), v.std(), cv2.Laplacian(cv2.GaussianBlur(v, (0, 0), 1.5), cv2.CV_32F).std()])
    q = np.array(q); z = lambda v: (v - np.median(v)) / (1.48 * np.median(np.abs(v - np.median(v))) + 1e-9); bad = np.maximum(z(q[:, 0]), 0) + np.maximum(z(q[:, 1]), 0) * .5 + np.maximum(-z(q[:, 3]), 0) * .5; return q, 1 / (1 + (bad / 6) ** 2)
def steady_block(a):
    cv2.setNumThreads(1); G = np.load(f'{DATA}/G.npy', mmap_mode='r'); w = np.load(f'{DATA}/quality.npz')['w']; N = len(G); S = np.load(f'{DATA}/steady.npy', mmap_mode='r+'); D = cv2.DISOpticalFlow_create(cv2.DISOPTICAL_FLOW_PRESET_MEDIUM); D.setFinestScale(1); D.setVariationalRefinementAlpha(40.); X, Y = np.meshgrid(np.arange(480, dtype='f4'), np.arange(360, dtype='f4')); cl = cv2.createCLAHE(3., (6, 5)); u8 = lambda v: cl.apply((np.clip(cv2.GaussianBlur(v, (0, 0), 1.2), 0, 1) * 255).astype('u1')); C = {}
    def get(k):
        if k not in C: v = np.array(G[k]); C[k] = (v, u8(v), cv2.GaussianBlur(v, (0, 0), 1.6))
        return C[k]
    for k in range(*a):
        v, c, b = get(k); num, den = v * w[k], np.full_like(v, w[k])
        for d in [j for j in range(-K, K + 1) if j and 0 <= k + j < N]:
            n, cn, bn = get(k + d); F = D.calc(c, cn, None); m = lambda q: cv2.remap(q, X + F[..., 0], Y + F[..., 1], cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE); r = cv2.GaussianBlur(np.abs(m(bn) - b), (0, 0), 2.); g = w[k + d] * np.exp(-(r / .012) ** 2) * np.exp(-(d / 2.5) ** 2); num += g * m(n); den += g
        S[k] = num / den; C = {q: z for q, z in C.items() if q > k - K - 1}
if __name__ == '__main__':
    from multiprocessing import get_context
    G = np.load(f'{DATA}/G.npy', mmap_mode='r'); N = len(G); x0, y0, x1, y1 = SP; bl = np.linspace(0, N, 25).astype(int); B = list(zip(bl[:-1], bl[1:])); hp = lambda v: v - cv2.GaussianBlur(v, (0, 0), 12); np.save(f'{DATA}/spine_ref.npy', hp(cv2.GaussianBlur(np.median(np.array(G[100:-20:12]), 0), (0, 0), 1.2))[y0:y1, x0:x1].astype('f4'))
    with get_context('spawn').Pool(4) as p:
        s = np.concatenate(p.map(spine_block, B, chunksize=1)); q, w = quality(); np.savez(f'{DATA}/quality.npz', q=q, w=w, spine=s); print('spine shift px (x, y), rotation deg', np.percentile(s[60:, :3], [2, 50, 98], axis=0).round(2).tolist(), 'match', np.percentile(s[60:, 3], [2, 50]).round(2)); print('frames with weight under .5:', int((w < .5).sum()), np.where(w < .5)[0][:60] + 48)
        np.lib.format.open_memmap(f'{DATA}/steady.npy', 'w+', 'f4', G.shape); p.map(steady_block, B, chunksize=1)
    S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); f = lambda v: np.median([1.48 * np.median(np.abs(np.array(v[k][20:300, 20:420]) - cv2.medianBlur(np.array(v[k][20:300, 20:420]), 5))) for k in range(60, N, 40)]); print('grain before and after', f(G).round(5), f(S).round(5))
