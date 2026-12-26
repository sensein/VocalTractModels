"""Separate the film into a head-fixed layer (skull, upper teeth), a jaw-fixed layer (mandible, lower teeth), and what is left.

X-ray shadows add up, so each head-aligned frame is written as head layer + jaw layer moved with the tracked jaw + remainder. The two
layers are estimated from 260 frames by alternation. The remainder shows the tongue surface through the teeth, tip included, relative
to its average over the film."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from scipy.ndimage import median_filter
SIZE = (480, 360); BOX = (90, 0, 350, 300)      # part of the remainder kept: x0, y0, x1, y1
def jaw_pose():
    S = np.load(f'{DATA}/soft.npz'); L, Me = median_filter(S['Linc'], (5, 1)), median_filter(S['menton'], (9, 1)); v = Me - L; an = np.arctan2(v[:, 1], v[:, 0]); return L, an - np.median(an), np.median(L, 0)
def jaw_to_head(k, P): L, d, L0 = P; c, s = np.cos(d[k]), np.sin(d[k]); R = np.array([[c, -s], [s, c]]); return np.c_[R, L[k] - R @ L0]
def main():
    G = np.load(f'{DATA}/steady.npy', mmap_mode='r'); P = jaw_pose(); N = len(G); fr = np.linspace(40, N - 40, 260).astype(int); F = np.stack([cv2.GaussianBlur(np.array(G[k]), (0, 0), .8) for k in fr]); H = np.median(F, 0); M = [jaw_to_head(k, P) for k in fr]
    w = lambda im, m, inv=0: cv2.warpAffine(im, m, SIZE, flags=cv2.INTER_LINEAR | (cv2.WARP_INVERSE_MAP if inv else 0), borderMode=cv2.BORDER_REPLICATE)
    for it in range(12):
        f = (lambda q: np.median(q, 0)) if it % 2 else (lambda q: q.mean(0)); J = f(np.stack([w(a - H, m, 1) for a, m in zip(F, M)])); W = np.stack([w(J, m) for m in M]); H = f(F - W)
    print('left over (sd of brightness)', float((F - H - W)[:, 40:200, 180:340].std()), 'before', float((F - F.mean(0))[:, 40:200, 180:340].std())); x0, y0, x1, y1 = BOX; R = np.lib.format.open_memmap(f'{DATA}/remainder.npy', 'w+', 'f4', (N, y1 - y0, x1 - x0))
    for k in range(N): r = np.array(G[k]) - H - w(J, jaw_to_head(k, P)); r = r[y0:y1, x0:x1]; R[k] = r - np.median(r[40:200, 60:220])
    np.savez(f'{DATA}/layers.npz', H=H, J=J, pose_L=P[0], pose_a=P[1], L0=P[2])
if __name__ == '__main__': main()
