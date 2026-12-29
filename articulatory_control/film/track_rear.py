"""Rear of the tongue from the soft palate down to the vallecula, and the epiglottis, on the picture without the jaw.

The first trace of the tongue (film/track_tongue.py) works on the remainder picture and stops where the tongue root meets the epiglottis. Here
only the jaw layer is subtracted (film/layers.py), which leaves the surface visible at every height. Below about the angle of the jaw two edges
can lie side by side: the epiglottis, which borders the airway, and the tongue root in front of it, a faint line that ends at the hyoid bone.
They are traced as separate curves. Settings were chosen on the frames called tune in marks/rear_tongue.json.
Marked frames also teach a rough guess of where the root lies; the final trace learns from all of them, and `check` from one half at a time.
  track_rear.py jawless | hyoid | trace | check"""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from film.curves import *; from film.layers import jaw_to_head, SIZE; from scipy.ndimage import map_coordinates, median_filter
BX = (90, 30, 240, 300)      # part kept: x0, y0, x1, y1
def jawless():
    """Picture minus the jaw layer (jawless.npy), and the picture itself (full.npy), both without slow changes of brightness across the image."""
    S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); Z = np.load(f'{DATA}/layers.npz'); P = (Z['pose_L'], Z['pose_a'], Z['L0']); x0, y0, x1, y1 = BX; O, U = [np.lib.format.open_memmap(f'{DATA}/{n}.npy', 'w+', 'f4', (len(S), y1 - y0, x1 - x0)) for n in ('jawless', 'full')]; flat = lambda r: (lambda b: (b - cv2.GaussianBlur(b, (0, 0), 18))[y0:y1, x0:x1])(cv2.GaussianBlur(r, (0, 0), .9))
    for k in range(len(S)): r = np.array(S[k]) - cv2.warpAffine(Z['J'], jaw_to_head(k, P), SIZE, flags=cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE); O[k] = flat(r); U[k] = flat(np.array(S[k]))
def hyoid():
    """Bright upper edge of the hyoid: an averaged patch, matched in every frame, with a smooth path through time."""
    J = np.load(f'{DATA}/jawless.npy', mmap_mode='r'); N = len(J); h = np.load(f'{DATA}/soft.npz')['hy']; ok = np.where(h[:, 2] > np.percentile(h[:, 2], 60))[0][::5]; H = lambda k, x, y: np.array(J[k])[int(y) - 14 - BX[1]:int(y) + 22 - BX[1], int(x) - 24 - BX[0]:int(x) + 14 - BX[0]]; T = np.mean([H(k, *h[k, :2]) for k in ok], 0)
    X, Y = np.arange(164, 208), np.arange(192, 246); C = np.stack([cv2.matchTemplate(np.array(J[k])[Y[0] - 14 - BX[1]:Y[-1] + 23 - BX[1] + 0, X[0] - 24 - BX[0]:X[-1] + 15 - BX[0]], T.astype('f4'), cv2.TM_CCOEFF_NORMED) for k in range(N)]); n, a, b = C.shape; F = C[0].copy(); B = []
    from scipy.ndimage import maximum_filter
    g = np.stack(np.meshgrid(np.arange(-4, 5), np.arange(-4, 5), indexing='ij'), -1).reshape(-1, 2); pen = .012 * (g ** 2).sum(1)
    for k in range(1, N):
        pad = np.pad(F, 4, constant_values=-1e9); V = np.stack([pad[4 + u:4 + u + a, 4 + v:4 + v + b] for u, v in g]) - pen[:, None, None]; B.append(V.argmax(0)); F = V.max(0) + C[k]
    i = np.unravel_index(F.argmax(), F.shape); p = [i]
    for q in B[::-1]: d = g[q[i]]; i = (i[0] + d[0], i[1] + d[1]); p.append(i)
    p = np.array(p[::-1]); s = C[np.arange(N), p[:, 0], p[:, 1]]; np.savez(f'{DATA}/hyoid.npz', xy=np.c_[X[0] + p[:, 1], Y[0] + p[:, 0]], score=s); print('hyoid match, 10th and 50th percentile', np.percentile(s, [10, 50]).round(2))
from film import track_tongue as TT; from scipy.interpolate import UnivariateSpline; from scipy.ndimage import gaussian_filter1d
CEN = TT.CEN; A2 = np.arange(252, 95, -3.); RA = np.arange(24, 126, 1.5); a2 = np.radians(A2); OF = np.arange(-18, 19, 1.); NS = 44; KY = np.array([160., 170, 180, 190]); YR = np.arange(140, 226, 2.); YE = np.arange(166, 250, 3.); XE = np.arange(98, 180, 1.); S0 = 48
def marks(): M = json.load(open(pathlib.Path(__file__).parent / 'marks/rear_tongue.json')); M.pop('note'); return {int(q): m for q, m in M.items()}
class Data:
    def __init__(s): s.J = np.load(f'{DATA}/jawless.npy', mmap_mode='r'); s.U = np.load(f'{DATA}/full.npy', mmap_mode='r'); s.h = np.load(f'{DATA}/hyoid.npz')['xy'].astype(float); s.r0 = np.load(f'{DATA}/tongue.npz')['r']; s.M = marks()
    def feat(s, k): f = np.array([np.interp(a, TT.ANG[::-1], s.r0[k][::-1]) for a in (170., 140.)]); return np.r_[1, (f - 85) / 10, (s.h[k] - [182, 212]) / 10]
def ridge(X, Y, lam=.5): return np.linalg.solve(X.T @ X + lam * np.diag([0, 1, 1, 1, 1]), X.T @ Y)
def learn(D, qs):
    """From marked frames: where the surface lies on each ray and row, where it ends, and where the epiglottis is, given the first trace and the hyoid."""
    F = {q: D.feat(q - S0) for q in qs}; R = {}
    def table(get, grid, n):
        W = np.full((len(grid), 5), np.nan)
        for j in range(len(grid)):
            g = [q for q in qs if np.isfinite(get[q][j])]
            if len(g) >= n: W[j] = ridge(np.stack([F[q] for q in g]), np.array([get[q][j] for q in g]))
        ok = np.where(np.isfinite(W[:, 0]))[0]; return np.stack([np.interp(np.arange(len(grid)), ok, W[ok, c]) for c in range(5)], 1)
    def polar(p): d = np.array(p, float) - CEN; an = np.degrees(np.arctan2(-d[:, 1], d[:, 0])) % 360; r = np.hypot(*d.T); o = np.argsort(an); an, r = an[o], r[o]; v = np.interp(A2, an, r); v[(A2 < an[0] - 1) | (A2 > an[-1] + 2)] = np.nan; return v
    def rows(p, Y, lo=0): p = np.array([v for v in p if v[1] >= lo], float).reshape(-1, 2); v = np.interp(Y, p[:, 1], p[:, 0]) if len(p) else np.full(len(Y), np.nan); v[(Y > (p[-1, 1] if len(p) else 0) + 1) | (Y < (p[0, 1] if len(p) else 0) - 1)] = np.nan; return v
    R['ray'] = table({q: polar(D.M[q]['tongue']) for q in qs}, A2, 6); R['row'] = table({q: rows(D.M[q]['tongue'], YR, 130) for q in qs}, YR, 8); R['epi'] = table({q: rows(D.M[q]['epiglottis'], YE) for q in qs}, YE, 6); R['end'] = ridge(np.stack([F[q] for q in qs]), np.stack([np.array(D.M[q]['tongue'][-1], float) - D.h[q - S0] for q in qs])); return R
def side(P, i, wr=.8, sc=.05, flip=1):
    """Evidence for a surface: tissue inside, darker outside, or a bright rim. Columns of P run outward (flip 1) or inward (-1)."""
    m = lambda a, b: np.mean([P[:, i + flip * j] for j in range(a, b)], 0); d = m(-4, 0) - m(1, 5); rim = m(-2, 1) - .5 * (m(-6, -3) + m(2, 5)); return np.tanh((d + wr * rim) / sc)
def rays(D, k): q = np.arange(RA[0] - 9, RA[-1] + 10.5, 1.5); X, Y = CEN[0] + q[None] * np.cos(a2)[:, None] - BX[0], CEN[1] - q[None] * np.sin(a2)[:, None] - BX[1]; return side(map_coordinates(np.array(D.J[k]), [Y, X], order=1, mode='nearest'), np.arange(6, 6 + len(RA)))
def first(D, R, ks):
    """Surface along rays from inside the tongue, held near the regression."""
    E = np.stack([rays(D, k) for k in ks]); p = np.stack([R['ray'] @ D.feat(k) for k in ks]); E = E - .003 * np.clip(np.abs(RA[None, None] - p[..., None]) - np.where(A2 > 200, 5., 4.)[None, :, None], 0, 15) ** 2 + np.where(A2 > 205, -.004, .0025)[None, :, None] * (RA - 75); return RA[0] + 1.5 * trace(E, (.003, .006, .01), pen=.05, cap=6.)[0]
def base(D, R, k, r):
    """Reference curve: the ray trace down to y 150, the regression below it, and the end beside the hyoid. NS points at equal distances."""
    y, x = CEN[1] - r * np.sin(a2), CEN[0] + r * np.cos(a2); g = (A2 > 100) & (A2 < 236); up = [(np.interp(v, y[g][::-1], x[g][::-1]), v) for v in np.arange(70, 151, 10.)]; f = D.feat(k); lo = [(np.interp(v, YR, R['row'] @ f), v) for v in KY]; e = D.h[k] + R['end'].T @ f; e[1] = max(e[1], D.h[k, 1] - 7); P = np.array(up + lo + [e]); s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; t = np.linspace(0, s[-1], NS); w = np.r_[np.ones(len(up)), np.full(4, .4), 1.]; return np.c_[[UnivariateSpline(s, P[:, c], w=w, s=len(s) * 2.)(t) for c in (0, 1)]].T
MIX = 1.; SHIFT = -.6          # px, median distance from the tuning marks
def surface(D, R, ks):
    """Second pass along the normals of the reference curve, which works for a steep root (front vowels) and a slanted one (low vowels)."""
    r = first(D, R, ks); C = gaussian_filter1d(np.stack([base(D, R, k, a) for k, a in zip(ks, r)]), 1., axis=0); G = np.gradient(C, axis=1); G /= np.linalg.norm(G, axis=2, keepdims=True); N = np.stack([G[..., 1], -G[..., 0]], -1); o = np.arange(OF[0] - 7, OF[-1] + 8); E = []
    for k, c, n in zip(ks, C, N): a, b = [side(map_coordinates(np.array(I[k]), [c[:, 1:] + n[:, 1:] * o - BX[1], c[:, :1] + n[:, :1] * o - BX[0]], order=1, mode='nearest'), np.arange(7, 7 + len(OF)), flip=-1) for I in (D.J, D.U)]; g = MIX * np.clip((c[:, 1:] - 158) / 10, 0, 1); E.append((1 - g) * a + g * b)          # below the jaw the picture itself shows the root
    E = np.stack(E); raw = E.copy(); low = np.clip((C[..., 1] - 160) / 20, 0, 1); E = E - .003 * np.clip(np.abs(OF) - 4, 0, 15) ** 2 + .01 * low[..., None] * OF; p, _ = trace(E, (.003, .006, .01), pen=.08, cap=3.); return C + N * (OF[0] + p + SHIFT)[..., None], np.take_along_axis(raw, p.astype(int)[..., None], 2)[..., 0]
EPI = dict(lp=.004, free=5., lean=.004, sc=.04)
def epiglottis(D, R, ks, L, wall):
    """Rear surface of the epiglottis on rows 166 to 247: dark airway behind it. At least 4 px in front of the wall and not in front of the tongue root."""
    o = np.arange(-7, 8); E = []; pr = np.stack([R['epi'] @ D.feat(k) for k in ks])
    for k, c, q in zip(ks, L, pr): X = XE[None] + o[:, None]; P = map_coordinates(np.array(D.J[k]), [np.broadcast_to((YE - BX[1])[None, :, None], (15, len(YE), len(XE))), np.broadcast_to((X - BX[0])[:, None], (15, len(YE), len(XE)))], order=1, mode='nearest'); d = P[7:12].mean(0) - P[2:7].mean(0); e = np.tanh(d / EPI['sc']); rt = np.interp(YE, *(lambda z: (z[:, 1], z[:, 0]))(c[np.argsort(c[:, 1])]), right=400); wl = np.interp(YE, wall[1], wall[0][k]); E.append(e - .05 * np.clip(XE[None] - rt[:, None] - 1, 0, 9) ** 2 - .05 * np.clip(wl[:, None] + 4 - XE[None], 0, 9) ** 2)
    E = np.stack(E); raw = E.copy(); E = E - EPI['lp'] * np.clip(np.abs(XE[None, None] - pr[..., None]) - EPI['free'], 0, 15) ** 2 - EPI['lean'] * (XE - 130); p, _ = trace(E, (.003, .006, .01), pen=.06, cap=3.); return XE[0] + p, np.take_along_axis(raw, p.astype(int)[..., None], 2)[..., 0]
def block(a): b0, b1, qs = a; D = Data(); R = learn(D, qs); W = np.load(f'{DATA}/airway.npz'); ks = np.arange(max(b0 - 12, 0), min(b1 + 12, len(D.J))); L, e = surface(D, R, ks); x, ee = epiglottis(D, R, ks, L, (W['wall'], W['wy'].astype(float))); o = slice(b0 - ks[0], b1 - ks[0]); return L[o], e[o], x[o], ee[o]
def run(use=('tune', 'test'), out='rear'):
    from multiprocessing import get_context; N = len(np.load(f'{DATA}/jawless.npy', mmap_mode='r')); qs = [q for q, m in marks().items() if m['set'] in use]; b = np.linspace(0, N, 25).astype(int)
    with get_context('spawn').Pool(4) as pool: Q = pool.map(block, [(i, j, qs) for i, j in zip(b[:-1], b[1:])], chunksize=1)
    L, e, x, ee = [np.concatenate([q[i] for q in Q]) for i in range(4)]; w = np.clip(np.load(f'{DATA}/quality.npz')['w'], .1, 1)[:, None]
    def smooth(Y, ev, s0): mu = np.median(Y, 0); d = np.clip(median_filter(Y, (3, 1)) - mu, -40, 40); l, V = np.linalg.eigh(d.T @ d / N); o = np.argsort(l)[::-1]; m = int(np.searchsorted(np.cumsum(l[o]) / l.sum(), .995)) + 1; return kalman(Y, (s0 ** 2 + 4. ** 2 * np.clip(1 - ev, 0, 1.5) ** 2) / w, mu, V[:, o[:m]], .1)[:2]
    Z, sd = smooth(np.concatenate([L[..., 0], L[..., 1]], 1), np.concatenate([e, e], 1), 1.2); x2, sx = smooth(x, ee, 1.5); np.savez(f'{DATA}/{out}.npz', L=np.stack([Z[:, :NS], Z[:, NS:]], -1).astype('f4'), edge=e.astype('f4'), sd=np.hypot(sd[:, :NS], sd[:, NS:]).astype('f4'), epi=x2.astype('f4'), epi_edge=ee.astype('f4'), epi_sd=sx.astype('f4'), ye=YE); print('edge strength along the surface', np.median(e, 0)[::6].round(2), 'epiglottis', np.median(ee, 0)[::5].round(2))
def check():
    """Distance from the marks (mm), each half of the marked frames against a trace that learned from the other half; first trace for comparison."""
    from film.compare_marks import to_line; M = marks(); run(('tune',), 'rear_a'); run(('test',), 'rear_b'); r0 = np.load(f'{DATA}/tongue.npz')['r']; res = {}; f = lambda d: [round(float(np.median(d)), 2), round(float(np.percentile(d, 90)), 2)]
    for s, z in (('test', 'rear_a'), ('tune', 'rear_b')):
        Z = np.load(f'{DATA}/{z}.npz')
        for q, m in M.items():
            if m['set'] != s: continue
            k = q - S0; p = np.array(m['tongue'], float); p = p[p[:, 1] >= 70]; y = p[:, 1]; e = np.array(m['epiglottis'], float).reshape(-1, 2); res[q] = dict(name=m['name'], set=s, y=y, new=to_line(p, Z['L'][k]) / 2.8, old=to_line(p, TT.points(r0[k])[:48]) / 2.8, epi=to_line(e, np.c_[Z['epi'][k], Z['ye']]) / 2.8 if len(e) else np.zeros(0))
    out = {}
    for s in ('test', 'tune', 'all'):
        R = [r for r in res.values() if s in (r['set'], 'all')]; y = np.concatenate([r['y'] for r in R]); out[s] = {n: {h: f(np.concatenate([r[h] for r in R])[g]) for h in ('old', 'new')} for n, g in (('dorsum, above row 100', y < 100), ('middle', (y >= 100) & (y <= 150)), ('root, below row 150', y > 150))}; out[s]['epiglottis'] = dict(new=f(np.concatenate([r['epi'] for r in R])))
    out['frames'] = {q: dict(name=r['name'], set=r['set'], root_old=round(float(np.median(r['old'][r['y'] > 150])), 1), root_new=round(float(np.median(r['new'][r['y'] > 150])), 1), max_old=round(float(r['old'].max()), 1), max_new=round(float(r['new'].max()), 1)) for q, r in res.items()}
    json.dump(out, open('results/rear_tongue.json', 'w'), indent=1, ensure_ascii=False); [print(s, json.dumps(out[s])) for s in ('test', 'tune', 'all')]; [print(q, *v.values()) for q, v in out['frames'].items()]
if __name__ == '__main__': dict(jawless=jawless, hyoid=hyoid, trace=run, check=check)[sys.argv[1]]()
