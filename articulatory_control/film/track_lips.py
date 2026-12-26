"""Lip protrusion: front edge of each lip in the head frame (cm forward of the upper incisors)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from scipy.ndimage import median_filter
G = np.load(f'{DATA}/G.npy', mmap_mode='r'); S = np.load(f'{DATA}/soft.npz'); N = len(G); PX = 28; X0, X1 = 345, 425
def edge(rows_of):
    E = np.zeros((N, X1 - X0)); k = 6
    for t in range(N):
        a, b = rows_of(t); q = cv2.GaussianBlur(np.array(G[t][:, X0 - 10:X1 + 10], 'f4'), (0, 0), 1.5)[max(a, 0):b].mean(0); c = np.cumsum(np.r_[0, q]); i = np.arange(10, 10 + X1 - X0); E[t] = ((c[i] - c[i - k]) - (c[i + k] - c[i])) / k      # bright behind, dark ahead
    E = E / E.std(); r = np.arange(E.shape[1]); D = np.zeros_like(E); B = np.zeros(E.shape, int); D[0] = E[0]; pen = .06 * (r[:, None] - r[None]) ** 2
    for t in range(1, N): q = D[t - 1][None] - pen; B[t] = q.argmax(1); D[t] = E[t] + q[r, B[t]]
    p = np.zeros(N, int); p[-1] = D[-1].argmax()
    for t in range(N - 1, 0, -1): p[t - 1] = B[t, p[t]]
    return X0 + p
if __name__ == '__main__':
    lo, up = median_filter(S['lo'].mean(1), 3), median_filter(S['up'].mean(1), 3); L = edge(lambda t: (int(lo[t]) + 6, int(lo[t]) + 20)); U = edge(lambda t: (int(up[t]) - 18, int(up[t]) - 5)); L, U = [(median_filter(v, 3) - 335) / PX for v in (L, U)]; np.savez(f'{DATA}/lips.npz', lower=L, upper=U, t=(np.arange(N) + 48) / 30.005)
    from film.fit_controller import EV, LAG_S; t = (np.arange(N) + 48) / 30.005
    for e, l in zip(EV, LAG_S): k = (t + l > e['v_on'] * .001 + .06) & (t + l < e['v_on'] * .001 + .2); print(e['item'], 'lower %.2f upper %.2f' % (L[k].mean(), U[k].mean()), end=' | ')
