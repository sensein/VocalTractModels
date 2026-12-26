"""Lower lip, traced again in columns that move with the lower teeth, with the static markers removed more widely.
The first trace used fixed columns, and its front end jumped to the markers when the mouth was open."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from scipy.ndimage import median_filter
S0 = 48; REF = np.array([335., 70.]); DX = np.arange(8, 38, 3); RY = np.arange(-30, 31)
def main():
    I = np.load(f'{DATA}/I.npy', mmap_mode='r'); R = np.load(f'{DATA}/rigid.npz'); S = dict(np.load(f'{DATA}/soft.npz')); N = len(S['gap']); Ui = median_filter(R['Uinc'][S0:S0 + N], (3, 1)); th = np.radians(median_filter(R['hrot'][S0:S0 + N], 5)); M = np.zeros((360, 480), 'u1'); [cv2.circle(M, (int(round(403.1 - 17.25 * k)), int(round(121 - 13.45 * k))), 8, 255, -1) for k in range(-1, 9)]; k = 5; E = np.zeros((N, len(DX), len(RY)))
    for t in range(N):
        im = cv2.GaussianBlur(cv2.inpaint((np.clip(np.array(I[t + S0]), 0, 1) * 255).astype('u1'), M, 3, cv2.INPAINT_TELEA).astype('f4') / 255, (0, 0), 1.3); L = S['Linc'][t]; X, Y = np.meshgrid(L[0] + DX, L[1] + np.arange(RY[0] - k, RY[-1] + k + 1)); c, q = np.cos(th[t]), np.sin(th[t]); dx, dy = X - REF[0], Y - REF[1]; P = cv2.remap(im, (c * dx - q * dy + Ui[t, 0]).astype('f4'), (q * dx + c * dy + Ui[t, 1]).astype('f4'), cv2.INTER_LINEAR); C = np.cumsum(np.pad(P, ((1, 0), (0, 0))), 0); i = np.arange(k, k + len(RY)); E[t] = (((C[i + k] - C[i]) - (C[i] - C[i - k])) / k).T
    E = -E / .012; n = len(RY); r = np.arange(n); pen = .12 * (r[:, None] - r[None]) ** 2; from film.track_soft_dp import track; Q = track(E, .12, .004); lo = Q + RY[0] + S['Linc'][:, 1:2]; np.savez(f'{DATA}/lower_lip.npz', lo=lo, x=S['Linc'][:, :1] + DX, top=np.percentile(lo, 20, axis=1)); return lo
if __name__ == '__main__':
    lo = main(); S = np.load(f'{DATA}/soft.npz'); u = np.percentile(S['up'], 80, axis=1); g = (np.percentile(lo, 20, axis=1) - u) / 28; o = S['gap'] / 28
    from film.sentences import EV, LAG_S; t = (np.arange(len(g)) + S0) / 30.005
    for e, l in zip(EV, LAG_S):
        k = (t + l > e['v_on'] * .001 + .05) & (t + l < e['v_on'] * .001 + .18); c = (t + l > (e.get('clo') or e['v_on'] - 100) * .001 + .02) & (t + l < e['v_on'] * .001 - .05); print(e['item'], 'vowel new %.2f old %.2f | closure new %.2f old %.2f' % (g[k].mean(), o[k].mean(), g[c].mean() if c.any() else np.nan, o[c].mean() if c.any() else np.nan))
