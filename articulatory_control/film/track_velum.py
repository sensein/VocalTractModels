"""Velopharyngeal port from the film: narrowest part of the dark airway between the velum and the rear pharyngeal wall.

For each row above the soft palate's lower edge, darkness is measured against the brighter tissue on both sides; the port signal is
the 20th percentile over the rows that the velum can reach. It is a width in units of full airway darkness, not a measured area."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2
from scipy.ndimage import median_filter, gaussian_filter
G = np.load(f'{DATA}/G.npy', mmap_mode='r'); N = len(G); X0, X1 = 90, 142; Y0, Y1 = 40, 122
AIR = np.round(np.interp(np.arange(Y0, Y1), [43, 73], [108, 114])).astype(int)      # where the airway runs in frames with an open port; a dark gap between velum and tongue lies farther forward
def track():
    V = np.array(G[:, Y0:Y1, X0:X1], 'f4'); V = np.stack([gaussian_filter(v, 1.0) for v in V]); W = np.zeros((N, Y1 - Y0)); C = np.zeros((N, Y1 - Y0)); x = np.arange(X1 - X0)
    air = np.percentile(np.array(G[:, 140:175, 112:130]), 20, axis=(1, 2))                     # darkness of the open pharynx in the same frame
    for t in range(N):
        for i, r in enumerate(V[t]):
            a = AIR[i] - X0; j = a - 12 + int(np.argmin(gaussian_filter(r, 1.5)[a - 12:a + 13])); edge = j in (a - 12, a + 12); l, h = r[max(j - 16, 0):j + 1].max(), r[j:j + 17].max(); b = min(l, h); d = np.clip(b - r, 0, None); p = max(j - 16, 0); d[:p + np.argmax(r[p:j + 1])] = 0; d[j + np.argmax(r[j:j + 17]):] = 0; W[t, i] = 0. if edge else d.sum() / max(b - air[t], .03) / 28; C[t, i] = j + X0
    return W, C
if __name__ == '__main__':
    W, C = track(); W = median_filter(W, (3, 5)); np.savez(f'{DATA}/velum.npz', W=W.astype('f4'), C=C.astype('f4')); print(W.mean(0)[::6].round(2))
    port = np.percentile(W[:, 3:33], 20, axis=1); np.savez(f'{DATA}/velum.npz', W=W.astype('f4'), C=C.astype('f4'), port=port, t=(np.arange(N) + 48) / 30.005)
