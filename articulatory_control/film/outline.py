"""The whole outline of the vocal tract per film frame, in head coordinates (film pixels), put together from the separate traces, with what
is seen and what is inferred kept apart."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np; from film import track_tongue as TT, track_lip_outline as LO
from scipy.ndimage import median_filter, gaussian_filter1d
HARD = np.array([(170, 31), (182, 22), (195, 16), (212, 14), (232, 15), (248, 19), (262, 26), (274, 36), (285, 46), (296, 55), (309, 63), (322, 71), (334, 73)], float)      # hard palate and the back of the upper incisors
ARY = np.array([(110, 284), (114, 274), (119, 264), (127, 257), (134, 262), (139, 274), (142, 290), (145, 306)], float)      # from the average of all frames aligned on the larynx
VES = np.array([(147, 240), (152, 256), (157, 276), (162, 294), (171, 309)], float); GLO = np.array([(146, 318), (173, 322)], float); VENT = np.array([(148, 309), (160, 312), (173, 315)], float)
T = np.load(f'{DATA}/tongue.npz'); W = np.load(f'{DATA}/airway.npz'); Q = np.load(f'{DATA}/lip_outline.npz'); TP = TT.points(T['r']); LIPS = LO.points(Q['Z'], Q['L']); VA = np.load(f'{DATA}/velum.npz'); WALLV = np.stack([np.interp(W['vy'], W['wy'], w) for w in W['wall']])
# rear surface of the velum: the wall plus the dark airway in front of it, so it lies on the wall when the port is shut
GAP = gaussian_filter1d(gaussian_filter1d(VA['W'].astype(float), 2.5, axis=1), .8, axis=0)[:, W['vy'] - 40] * 28 * 1.15; REAR = np.minimum(WALLV + np.where(GAP > 1.5, GAP, 0), W['vel'] - 5); REAR = gaussian_filter1d(REAR, 1., axis=1)
LARX = gaussian_filter1d(W['lar'], 1., axis=0); EDGE = median_filter(T['edge'], (3, 3)); NT = median_filter(np.array([TT.tip(a, b) for a, b in zip(T['r'], EDGE)]), 7) + 1
def round_(P, n=2):
    for _ in range(n): P = np.vstack([P[:1], np.stack([.75 * P[:-1] + .25 * P[1:], .25 * P[:-1] + .75 * P[1:]], 1).reshape(-1, 2), P[-1:]])
    return P
def parts(k):
    """List of (name, points, seen: bool or per-point array)."""
    wn = int((W['wy'] < 284 + LARX[k, 1]).sum()) + 1; n = NT[k]; y = W['vy'].astype(float); c = W['vel'][k]; off = LARX[k]; out = [('Tongue surface', TP[k][:n], EDGE[k][:n] > .25)]
    tg = TP[k][TT.ANG > 105]; o = np.argsort(tg[:, 1]); tx = np.interp(y, tg[o, 1], tg[o, 0], left=400, right=400); rear, front = np.c_[REAR[k], y], np.c_[np.maximum(np.minimum(c + 6, tx - 1), REAR[k] + 2), y]; tip = np.array([[c[-1], y[-1] + 4], [c[-1] + 3, y[-1] + 3]]); up = np.array([(172, 19), (155, 22), (140, 26), (128, 32)], float); low = np.array([(165, 35), (152, 38), (140, 41)], float); d = c[0] - 119; up[3, 0] = up[3, 0] * .5 + (REAR[k][0] + 3) * .5
    up[2:, 0] += d * np.array([.5, 1]); low[1:, 0] += d * np.array([.3, .8]); out += [('Hard palate', HARD, True), ('Velum', round_(np.vstack([up, rear[:2]])), False), ('Velum', round_(np.vstack([rear[1:], np.minimum(tip, np.r_[tx[-1], tx[-1]][:, None] - 1) * [1, 0] + tip * [0, 1], front[:0:-1]])), True), ('Velum', round_(np.vstack([front[1::-1], low[::-1], HARD[:1]])), False)]
    out += [('Rear pharyngeal wall', np.c_[W['wall'][k], W['wy']][:wn], (median_filter(W['wall_e'][k], 3) > .25)[:wn]), ('Larynx', ARY + off, True), ('Larynx', VES + off, True), ('Larynx', np.vstack([TP[k][:1], VES[:1] + off]), False), ('Glottis, white (from average)', GLO + off, True)]
    u, l, L = LIPS[0][k], LIPS[1][k], Q['L'][k]; u = u[u[:, 0] > 331]; l = l[(l[:, 0] > L[0] + 3) | (np.arange(len(l)) > 12)]; out.append(('Tongue surface', np.vstack([TP[k][n - 1:n], np.maximum(TP[k][n - 1] + [-6, 12], [0, L[1] + 12]), L + [-9, 20], L + [-4, 6]]), False))
    return out + [('Lips and chin', round_(u), True), ('Lips and chin', round_(l), True), ('Lips and chin', np.vstack([LIPS[1][k][-1:], LIPS[2][k]]), True)]
def port(): return np.percentile((REAR - WALLV)[:, W['vy'] < 95], 15, axis=1) / 28
if __name__ == '__main__':
    from film.fit_controller import EV, LAG_S; from film.sentences import SEG; from film.fit_sentences import LAGS
    p = port(); V = np.load(f'{DATA}/velum.npz')['port']; t = (np.arange(len(p)) + 48) / 30.005; print('velum to wall (cm), all frames', np.percentile(p, [5, 50, 95]).round(2), 'against darkness of the airway r', np.corrcoef(p, V)[0, 1].round(2)); h = -W['lar'][:, 1] / 28; F = np.load(f'{DATA}/f0.npz')['f0']; R = {}
    for e, l in zip(EV, LAG_S): k = np.abs(t + l - e['t_v'] * .001) < .06; R.setdefault(e['item'].replace("'", '')[-1 if e['item'][-1] not in 'ptkn' else -2], []).append(h[k].mean())
    print('larynx height by vowel (cm)', {a: np.mean(b).round(2) for a, b in R.items()}); print('port by consonant', {c: round(float(np.mean([p[np.abs(t + l - q) < .03].mean() for q, l in z])), 2) for c, z in {'n': [(13.22, LAG_S[7])], 's': [(14.55, LAG_S[8])]}.items()})
    for i in (0, 1):
        a, b = SEG[i][0][1] - LAGS[i], SEG[i][-1][2] - LAGS[i]; k = np.where((t > a) & (t < b))[0]; f = np.array([np.nanmedian(np.where(F[int((t[j] + LAGS[i]) * 1000) - 8:int((t[j] + LAGS[i]) * 1000) + 9] > 60, F[int((t[j] + LAGS[i]) * 1000) - 8:int((t[j] + LAGS[i]) * 1000) + 9], np.nan)) for j in k]); g = np.isfinite(f); print('sentence', i + 1, 'larynx height against F0 r', np.corrcoef(h[k][g], f[g])[0, 1].round(2), 'slope Hz per cm', np.polyfit(h[k][g], f[g], 1)[0].round(1), 'height range cm', np.ptp(h[k]).round(2), 'port at /n/', [(round(float(p[np.abs(t - (x + y) / 2 + LAGS[i]) < .03].max()), 2)) for q, x, y in SEG[i] if q == 'n'], 'at stops', [(round(float(p[np.abs(t - (x + y) / 2 + LAGS[i]) < .02].mean()), 2)) for q, x, y in SEG[i] if q in 'ptkbdgsz'])
