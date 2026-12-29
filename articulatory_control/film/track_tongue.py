"""Tongue surface from root to tip, traced in the remainder picture (film/layers.py) as distance from a fixed point inside the tongue
at 61 angles. Tissue is brighter than air, so the surface is where brightness falls outward. The line may not pass the palate or the
rear pharyngeal wall. In closures heard in the sound it must reach the palate: /k/ and /g/ at the back, /t d n s z/ at the front.
Edge strength per angle says how well each part is seen."""
import sys, pathlib, json, re; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.curves import *; import cv2; from scipy.ndimage import map_coordinates
CEN = np.array([215., 128.]); ANG = np.arange(228, -14, -4.); RAD = np.arange(24, 126, 1.5); S0 = 48; A = np.radians(ANG)
PALATE = np.array([(150, 58), (160, 42), (170, 31), (182, 22), (195, 16), (212, 14), (232, 15), (248, 19), (262, 26), (274, 36), (285, 47), (296, 58), (305, 68), (313, 78), (320, 90), (322, 100), (320, 118)], float)      # lower surface, read from the furthest reach of the tongue and the bone line
def radius_of(P):
    """Distance from CEN to a polyline along each ray (inf where it does not cross)."""
    d = P - CEN; a = np.degrees(np.arctan2(-d[:, 1], d[:, 0])); r = np.hypot(*d.T); a = np.where(a < -90, a + 360, a); o = np.argsort(a); out = np.full(len(ANG), np.inf); k = (ANG >= a.min()) & (ANG <= a.max()); out[k] = 1 / np.interp(ANG[k], a[o], 1 / r[o]); return out
def closures(front):
    """Picture times of closures, from the sound: at the front (t d n s z) or the back (k g) of the tongue."""
    E = json.load(open('results/film_events.json')); L = np.load('results/sync.npz')['lag']; S = set('tdnsz') if front else set('kg'); out = []
    for e, l in zip(E, L):
        n = e['item'].replace("'", ''); on, off = e['v_on'] * .001, e['v_off'] * .001
        if n[2:3] == 'n' and len(n) == 4 and front: out.append((e['nc'] * .001 - l, e['nr'] * .001 - l))
        elif n[2:3] == 'z' and front: out.append((e['con'] * .001 - l, on - .01 - l))
        elif n[2:3] == 's' and front: out.append((e['con'] * .001 + .02 - l, on - .03 - l))
        elif n[2:3] in S and len(n) >= 4: out.append(((e['clo'] * .001 if e.get('clo') else on - .10) - l, (e['burst'] * .001 if e.get('burst') else on - .01) - l))
        if n[-1] in S and (len(n) == 5 or (len(n) == 3 and n[1] != 'ə')): out.append((e['clo2'] * .001 - l, e['burst2'] * .001 - l) if 'clo2' in e else (e['nc'] * .001 - l, off - l))
    from film.sentences import SEG
    for G, l in zip(SEG, (-.018, -.050)): out += [(a - l, b - l) for p, a, b in G if p in S]
    return out
def energy(R, k):
    from film.layers import BOX
    r = cv2.GaussianBlur(np.array(R[k]), (0, 0), 1.2); q = np.arange(RAD[0] - 9, RAD[-1] + 10.5, 1.5); X, Y = CEN[0] + q[None] * np.cos(A)[:, None] - BOX[0], CEN[1] - q[None] * np.sin(A)[:, None] - BOX[1]
    P = map_coordinates(r, [Y, X], order=1, mode='nearest'); i = np.arange(6, 6 + len(RAD)); m = lambda a, b: np.mean([P[:, i + j] for j in range(a, b)], 0); d = m(-4, 0) - m(1, 5); rim = m(-2, 1) - .5 * (m(-6, -3) + m(2, 5)); return np.tanh((d + .8 * rim) / .05)
ARC = 1.
def block(a):
    global ARC
    if len(a) > 2: ARC = a[2]
    a = a[:2]
    cv2.setNumThreads(1); k0, k1 = a; R = np.load(f'{DATA}/remainder.npy', mmap_mode='r'); ks = np.arange(max(k0 - 12, 0), min(k1 + 12, len(R))); E = np.stack([energy(R, k) for k in ks]); raw = E.copy(); body = np.load(f'{DATA}/body.npz')['c'][ks]; W = np.load(f'{DATA}/airway.npz'); S = np.load(f'{DATA}/soft.npz'); g = RAD[None, None]; tm = (ks + S0) / 30.005
    d = CEN - body[:, :2]; b = d[:, :1] * np.cos(A) - d[:, 1:] * np.sin(A); c = (d ** 2).sum(1)[:, None] - 68.6 ** 2; arc = -b + np.sqrt(np.maximum(b ** 2 - c, 0)); on = (ANG > 118) & (ANG < 186); arcw = ARC * np.where(np.isfinite(arc), 1., 0.); arc = np.nan_to_num(arc, nan=70.); E[:, on] -= arcw[:, on, None] * .009 * np.clip(g - arc[:, on, None] - 6, 0, 18) ** 2          # arc of the tongue body, film/track_body.py
    root = np.stack([radius_of(np.c_[S['root'][k], S['yy'].astype(float)]) for k in ks]); lo = ANG > 192; fin = np.isfinite(root[:, lo])[..., None]; E[:, lo] -= np.where(fin, .009 * np.clip(np.abs(g - np.where(fin[..., 0], root[:, lo], 0)[..., None]) - 5, 0, 18) ** 2, 0)          # tongue root, film/track_soft.py
    lim = np.minimum(radius_of(PALATE)[None], np.stack([radius_of(np.c_[W['wall'][k] + 2., W['wy'].astype(float)]) for k in ks])); E -= .05 * np.clip(g - np.minimum(lim, 400)[..., None] - 2, 0, 30) ** 2; E += .0025 * (g - 75)          # a small preference for the outermost edge, because the teeth make edges inside the tongue
    cl = np.zeros(len(ks), int)
    for front, bit in ((0, 1), (1, 2)):
        z = np.array([any(p + .012 < q < r - .012 for p, r in closures(front)) for q in tm]); cl += bit * z
        for i in np.where(z)[0]:
            if front: j = np.where((ANG >= 28) & (ANG <= 44))[0]; E[i, j] -= .02 * np.clip(lim[i, j][:, None] - g[0, 0][None] - 4, 0, 12) ** 2
            else: gap = lim[i] - arc[i]; j0 = np.where((ANG > 84) & (ANG < 150), gap, 99).argmin(); j = slice(j0 - 1, j0 + 2); E[i, j] -= .02 * np.clip(lim[i, j][:, None] - g[0, 0][None] - 3, 0, 12) ** 2
    p, _ = trace(E, (.003, .006, .01), pen=.10, cap=6.); o = slice(k0 - ks[0], k1 - ks[0]); return p[o], np.take_along_axis(raw, p.astype(int)[..., None], 2)[..., 0][o], cl[o]
def points(r): return np.stack([CEN[0] + r * np.cos(A), CEN[1] - r * np.sin(A)], -1)
def tip(r, edge):
    """Index of the last ray shown: the end of the visible front surface (edge above .3, gaps of one ray allowed), at most just below the most forward point."""
    x = np.where((ANG < 60) & (ANG > -8), CEN[0] + r * np.cos(A), 0); n = min(int(x.argmax()) + 2, len(ANG) - 1); j = int(np.argmin(np.abs(ANG - 48)))
    while j < n and (edge[j + 1] > .3 or edge[min(j + 2, len(edge) - 1)] > .3): j += 1
    return j
if __name__ == '__main__':
    from multiprocessing import get_context
    N = len(np.load(f'{DATA}/remainder.npy', mmap_mode='r')); b = np.linspace(0, N, 33).astype(int)
    with get_context('spawn').Pool(4) as pool: Q = pool.map(block, list(zip(b[:-1], b[1:])), chunksize=1)
    p, e, cl = [np.concatenate([q[i] for q in Q]) for i in range(3)]; Y = RAD[0] + 1.5 * p; w = np.load(f'{DATA}/quality.npz')['w']; mu = np.median(Y, 0); d = np.clip(median_filter(Y, (3, 1)) - mu, -40, 40); l, V = np.linalg.eigh(d.T @ d / N); o = np.argsort(l)[::-1]; m = int(np.searchsorted(np.cumsum(l[o]) / l.sum(), .995)) + 1; R = (1.2 ** 2 + 5. ** 2 * np.clip(1 - e, 0, 1.5) ** 2) / np.clip(w, .1, 1)[:, None]
    ll = {q: kalman(Y, R, mu, V[:, o[:m]], q, passes=1)[3] for q in (.03, .1, .3, 1.)}; q = max(ll, key=ll.get); r = kalman(Y, R, mu, V[:, o[:m]], q)[0]; r = uniform_filter1d(r, 3, axis=1); print('modes', m, 'process noise', {a: round(b) for a, b in ll.items()}, 'taken', q)     # smoothed through time, poor frames and faint edges with less weight
    np.savez(f'{DATA}/tongue.npz', r=r.astype('f4'), edge=e.astype('f4'), ang=ANG, cen=CEN, closure=cl); print('edge strength by angle', dict(zip(ANG[::5].astype(int).tolist(), np.median(e, 0)[::5].round(2).tolist())), 'closure frames', np.bincount(cl))
