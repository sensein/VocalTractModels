"""The whole outline of the vocal tract per film frame, in head coordinates (film pixels), put together from the separate traces, with what
is seen and what is inferred kept apart."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np; from film import track_tongue as TT, track_lip_outline as LO
from scipy.ndimage import median_filter, gaussian_filter1d
HARD = np.array([(170, 31), (182, 22), (195, 16), (212, 14), (232, 15), (248, 19), (262, 26), (274, 36), (285, 46), (296, 55), (309, 63), (322, 71), (334, 73)], float)      # hard palate and the back of the upper incisors
ARY = np.array([(110, 284), (114, 274), (119, 264), (127, 257), (134, 262), (139, 274), (142, 290), (145, 306)], float)      # from the average of all frames aligned on the larynx
VES = np.array([(147, 240), (152, 256), (157, 276), (162, 294), (171, 309)], float); GLO = np.array([(146, 318), (173, 322)], float); VENT = np.array([(148, 309), (160, 312), (173, 315)], float)
T = dict(np.load(f'{DATA}/tongue_fast.npz'), closure=np.load(f'{DATA}/tongue.npz')['closure']); W = np.load(f'{DATA}/airway.npz'); Q = np.load(f'{DATA}/lip_outline.npz'); LIPS = LO.points(Q['Z'], Q['L']); VS = np.load(f'{DATA}/velum_shape.npz')
FY = VS['y0'] + (VS['tip'][:, 1:] - VS['y0']) * VS['s']; UND = gaussian_filter1d(VS['under'], 1.5, axis=1)      # rows of the velum's front edge, and its lower surface in front of that
LARX = gaussian_filter1d(W['lar'], 1., axis=0); RT = np.load(f'{DATA}/rear.npz'); HYO = np.load(f'{DATA}/hyoid.npz')
AN = np.arange(252, -14, -4.); X_ = len(AN) - len(TT.ANG)      # rays from the vallecula to the tip
def join():
    """Root of the tongue from film/track_rear.py, the rest from film/track_fast.py, blended between the rays at 200 and 176 degrees. Below its end the rear trace repeats its last point. The last point lies where the visible front ends, between two rays."""
    n = len(T['r']); P = np.zeros((n, len(AN), 2)); E = np.zeros((n, len(AN))); S = np.zeros((n, len(AN))); a = np.radians(AN); g = np.clip((AN - 176) / 24, 0, 1); re = median_filter(RT['edge'], (3, 3)); N = np.zeros(n, int)
    for k in range(n):
        d = RT['L'][k] - TT.CEN; an = np.unwrap(np.arctan2(-d[:, 1], d[:, 0]) % (2 * np.pi)); o = np.argsort(an); r = np.interp(a, an[o], np.hypot(*d.T)[o]); r = g * r + (1 - g) * np.r_[np.full(X_, 99.), T['r'][k]]; ab = a.copy(); j = int(np.argmax(AN <= T['end'][k])); r[j] = np.interp(T['end'][k], AN[::-1], r[::-1]); ab[j] = np.radians(T['end'][k]); N[k] = j + 1
        P[k] = np.stack([TT.CEN[0] + r * np.cos(ab), TT.CEN[1] - r * np.sin(ab)], -1); low = a > an.max(); P[k][low] = RT['L'][k, -1]; E[k] = g * np.interp(a, an[o], re[k][o]) + (1 - g) * np.r_[np.zeros(X_), T['e'][k]]; S[k] = g * 2. + (1 - g) * np.r_[np.full(X_, 2.), 1.45 * T['sd'][k]]          # S: standard error in pixels; 1.45 makes two thirds of the held-out marks lie within one
    return P, E, S, N
TP0, EDGE0, TSE0, NT0 = join()          # trace on rays, the first guess of film/free_contour.py
_free = pathlib.Path(f'{DATA}/tongue_free_all.npz'); FREE = dict(np.load(_free)) if _free.exists() else None; CAL = 1.5          # CAL: two thirds of the held-out marks lie within CAL times the computed error
if FREE is None: TP, EDGE, TSE, NT, UNDER = TP0, EDGE0, TSE0, NT0, None
else:          # TP: root over the blade to the tip, which is the foremost point (the first NT points; the rest runs down the front of the bright patch); UNDER: from the tip down and back
    from film.underside import behind; I_TIP = 40; _P = FREE['P'].copy(); IN_BONE = np.zeros((len(_P), _P.shape[1] - 24))
    for _k in range(len(_P)):          # the root keeps the trace of film/track_rear.py, which was checked there
        _d = _P[_k] - TT.CEN; _w = np.clip((np.degrees(np.arctan2(-_d[:, 1], _d[:, 0])) % 360 - 150) / 25, 0, 1) * (np.arange(len(_P[_k])) < 24); _j = np.where(_w > 0)[0]; _q = TP0[_k][:NT0[_k]]; _s = np.r_[0, np.cumsum(np.hypot(*np.diff(_q, axis=0).T))]; _u = np.linspace(0, _s[-1], 400); _q = np.c_[np.interp(_u, _s, _q[:, 0]), np.interp(_u, _s, _q[:, 1])]
        for _i in _j: _P[_k, _i] += _w[_i] * (_q[np.hypot(*(_q - _P[_k, _i]).T).argmin()] - _P[_k, _i])
        _P[_k, 24:], IN_BONE[_k] = behind(_P[_k, 24:], _k)          # tissue can't lie inside the teeth or the chin
    TP = _P[:, :I_TIP]; _s = np.sqrt((FREE['sd'] ** 2).mean(2)); _s[:, 24:] = np.sqrt(_s[:, 24:] ** 2 + (.5 * IN_BONE) ** 2); TSE = (CAL * np.sqrt(_s ** 2 + .8 ** 2))[:, :I_TIP]; NT = 24 + TP[:, 24:, 0].argmax(1) + 1; EDGE = (FREE['raw_sd'] < np.where(np.arange(46) < 24, 1.9, np.where(np.arange(46) < 34, 2.2, 3.6))).astype(float)[:, :I_TIP]          # seen: nine tenths of held-out marks beside such points lie within about 1 mm
    BELOW = dict(np.load(f'{DATA}/underside.npz')); UNDER, UNDER_SEEN, UNDER_SE, SPINE = BELOW['line'], BELOW['seen'] > 0, BELOW['se'], BELOW['spine']          # film/underside.py: from the tip down and back toward the mental spine, where the genioglossus starts
def epiglottis(k):
    """Rear surface of the epiglottis from the height where it leaves the tongue root down to the larynx, with a flag per point for a visible edge."""
    y, x = RT['ye'], RT['epi'][k]; L = RT['L'][k]; o = np.argsort(L[:, 1]); rt = np.interp(y, L[o, 1], L[o, 0]); m = (y < 238 + LARX[k, 1]) & ((rt - x > 2) | (y > L[-1, 1])); i = np.where(m)[0]; i = np.arange(i[0], i[-1] + 1); return np.c_[x, y][i], median_filter(RT['epi_edge'][k], 3)[i] > .25
THICK = 12.      # px, epiglottis with its mucosa
def front(k):
    """Front border of the airway, larynx to soft palate, as one line for the area function: the tongue root, or behind it the epiglottis. Where air lies on both sides of the epiglottis, the passage in front of it is added to the one behind."""
    L = RT['L'][k]; o = np.argsort(L[:, 1]); y = np.arange(100, 247., 3); rt = np.interp(y, L[o, 1], L[o, 0]); q, _ = epiglottis(k); e = np.interp(y, q[:, 1], q[:, 0], left=999, right=q[-1, 0]); x = np.where(y < q[0, 1], rt, np.minimum(rt, e + np.where(y < L[-1, 1], np.maximum(rt - e - THICK, 0), 0))); v = VES + LARX[k]; m = y < v[0, 1] - 4; return np.vstack([v[::-1], np.c_[x, y][m][::-1]])
def round_(P, n=2):
    for _ in range(n): P = np.vstack([P[:1], np.stack([.75 * P[:-1] + .25 * P[1:], .25 * P[:-1] + .75 * P[1:]], 1).reshape(-1, 2), P[-1:]])
    return P
def velum(k):
    """Rear surface from row 24 down to the tip, front edge from the tip up, and the lower surface toward the hard palate with a flag per point for a visible edge, and a flag for rear points that are seen and not only placed on the wall."""
    y, x, t = VS['sy'], VS['surf'][k], VS['tip'][k]; m = (y >= 24) & (y < t[1] - 3); g = (FY[k] > 48) & (FY[k] < t[1] - 3); rear = np.vstack([np.c_[x, y][m], t[None]]); front = np.c_[VS['front'][k], FY[k]][g][::-1]; _a = np.degrees(np.arctan2(TT.CEN[1] - TP[k][:, 1], TP[k][:, 0] - TT.CEN[0])) % 360; q = TP[k][(_a > 105) & (_a < 200) & (np.arange(len(_a)) < NT[k])]; q = q[np.argsort(q[:, 1])]; front[:, 0] = np.minimum(front[:, 0], np.maximum(np.interp(front[:, 1], q[:, 1], q[:, 0], left=400) - 1, np.interp(front[:, 1], y, x) + 3)); u = np.c_[VS['ux'], UND[k]]; o = (u[:, 0] > front[-1, 0] + 3) & (u[:, 0] < 164)
    off = np.r_[(y[m] >= 40) | (x[m] - np.interp(y[m], W['wy'], W['wall'][k]) > 3), True]; return rear, front, u[o], VS['under_e'][k][o] > .3, off
def parts(k):
    """List of (name, points, seen: bool or per-point array)."""
    wn = int((W['wy'] < 284 + LARX[k, 1]).sum()) + 1; n = NT[k]; b = int(np.argmax(np.hypot(*(TP[k] - TP[k][0]).T) > .3)) - 1; off = LARX[k]; out = [('Tongue surface', TP[k][b:n], EDGE[k][b:n] > .25) if FREE is None else ('Tongue surface', np.vstack([TP[k][b:n], UNDER[k][1:]]), np.r_[EDGE[k][b:n] > .25, UNDER_SEEN[k][1:]])]; ep, es = epiglottis(k)
    rear, front, low, seen, free = velum(k); up = np.array([(172, 19), (155, 19), (138, 19), (124, 21)], float); up[:, 0] = 172 - (172 - up[:, 0]) * (172 - rear[0, 0] - 4) / 48
    out += [('Hard palate', HARD, True), ('Velum', round_(np.vstack([up, rear[:1]])), False), ('Velum', round_(np.vstack([rear, front])), np.repeat(np.r_[free, np.ones(len(front), bool)], 4)), ('Velum', round_(np.vstack([front[-1:], low, HARD[:1]]), 1), np.repeat(np.r_[True, seen, False], 2))]
    out += [('Rear pharyngeal wall', np.c_[W['wall'][k], W['wy']][:wn], (median_filter(W['wall_e'][k], 3) > .25)[:wn]), ('Larynx', ARY + off, True), ('Larynx', VES + off, True), ('Epiglottis', ep, es), ('Epiglottis', round_(np.vstack([TP[k][:1], [(TP[k][0, 0] + ep[-1, 0]) / 2, TP[k][0, 1] + 10], ep[-1:]])), False), ('Larynx', np.vstack([ep[-1:], VES[:1] + off]), False), ('Glottis, white (from average)', GLO + off, True)]
    u, l, L = LIPS[0][k], LIPS[1][k], Q['L'][k]; u = u[u[:, 0] > 331]; l = l[(l[:, 0] > L[0] + 3) | (np.arange(len(l)) > 12)]; out += [('Tongue surface', np.vstack([TP[k][n - 1:n], np.maximum(TP[k][n - 1] + [-6, 12], [0, L[1] + 12]), L + [-9, 20], L + [-4, 6]]), False)] if FREE is None else []
    return out + [('Lips and chin', round_(u), True), ('Lips and chin', round_(l), True), ('Lips and chin', np.vstack([LIPS[1][k][-1:], LIPS[2][k]]), True)]
def port(): return VS['port']
if __name__ == '__main__':
    from film.fit_controller import EV, LAG_S; from film.sentences import SEG; from film.fit_sentences import LAGS
    p = port(); V = np.load(f'{DATA}/velum.npz')['port']; t = (np.arange(len(p)) + 48) / 30.005; print('velum to wall (cm), all frames', np.percentile(p, [5, 50, 95]).round(2), 'against darkness of the airway r', np.corrcoef(p, V)[0, 1].round(2)); h = -W['lar'][:, 1] / 28; F = np.load(f'{DATA}/f0.npz')['f0']; R = {}
    for e, l in zip(EV, LAG_S): k = np.abs(t + l - e['t_v'] * .001) < .06; R.setdefault(e['item'].replace("'", '')[-1 if e['item'][-1] not in 'ptkn' else -2], []).append(h[k].mean())
    print('larynx height by vowel (cm)', {a: np.mean(b).round(2) for a, b in R.items()}); print('port by consonant', {c: round(float(np.mean([p[np.abs(t + l - q) < .03].mean() for q, l in z])), 2) for c, z in {'n': [(13.22, LAG_S[7])], 's': [(14.55, LAG_S[8])]}.items()})
    for i in (0, 1):
        a, b = SEG[i][0][1] - LAGS[i], SEG[i][-1][2] - LAGS[i]; k = np.where((t > a) & (t < b))[0]; f = np.array([np.nanmedian(np.where(F[int((t[j] + LAGS[i]) * 1000) - 8:int((t[j] + LAGS[i]) * 1000) + 9] > 60, F[int((t[j] + LAGS[i]) * 1000) - 8:int((t[j] + LAGS[i]) * 1000) + 9], np.nan)) for j in k]); g = np.isfinite(f); print('sentence', i + 1, 'larynx height against F0 r', np.corrcoef(h[k][g], f[g])[0, 1].round(2), 'slope Hz per cm', np.polyfit(h[k][g], f[g], 1)[0].round(1), 'height range cm', np.ptp(h[k]).round(2), 'port at /n/', [(round(float(p[np.abs(t - (x + y) / 2 + LAGS[i]) < .03].max()), 2)) for q, x, y in SEG[i] if q == 'n'], 'at stops', [(round(float(p[np.abs(t - (x + y) / 2 + LAGS[i]) < .02].mean()), 2)) for q, x, y in SEG[i] if q in 'ptkbdgsz'])
