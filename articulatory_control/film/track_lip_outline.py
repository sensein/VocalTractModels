"""Outline of both lips and the chin, by local thresholds, continuity, and an uncertainty for each point.

The picture is the combined frame (film/steady.py), in log brightness. The bright markers fixed to the film are painted out, and the slope of brightness toward the
edge of the x-ray beam, which reaches the front of the lips, is measured in film coordinates and subtracted. The upper lip is measured along rays from a point
fixed to the head, the lower lip along rays from a point that moves with the lower teeth, the chin along rows that move with them. Each ray keeps every candidate
edge (film/local_edge.py). The first choice follows the contour from ray to ray, a Kalman smoother joins the frames, and its prediction, with its
uncertainty, then chooses again among the candidates. A candidate far from the prediction is never ruled out, so a quick pout can still be followed.
track_lip_outline.py picture | trace | check"""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.curves import *; from film.local_edge import evidence; import cv2; from scipy.ndimage import map_coordinates
S0 = 48; REF = np.array([335., 70.]); BOX = (300, 424, 0, 184)
CU = np.array([346., 40.]); AU = np.arange(-146, 47, 8.); OL = np.array([15., 25.]); AL = np.arange(164, -63, -8.); CY = np.arange(44, 112, 6.); RL = np.arange(2, 62, 1.); CX = np.arange(-6, 34, 1.)
def markers(): M = np.zeros((360, 480), 'u1'); [cv2.circle(M, (int(round(403.1 - 17.25 * k)), int(round(121 - 13.45 * k))), 8, 255, -1) for k in range(-1, 9)]; return M
def picture():
    """Log brightness around the lips for every frame, without the markers and without the slope toward the edge of the beam."""
    S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); R = np.load(f'{DATA}/rigid.npz'); I = np.load(f'{DATA}/I.npy', mmap_mode='r'); N = len(S); U = median_filter(R['Uinc'][S0:S0 + N], (3, 1)); th = np.radians(median_filter(R['hrot'][S0:S0 + N], 5)); x0, x1, y0, y1 = BOX; M = markers()
    F = []; fx, fy = 320, 0                          # slope: the brightness of air in film coordinates, from every fourth frame
    for t in range(0, N, 4): g = cv2.inpaint((np.clip(np.array(I[t + S0]), 0, 1) * 255).astype('u1'), M, 3, cv2.INPAINT_TELEA).astype('f4') / 255; F.append(np.log(cv2.GaussianBlur(np.maximum(g, .02), (0, 0), 2.))[:250, fx:470])
    F = np.array(F); off = np.zeros(len(F))
    for _ in range(4): B = np.percentile(F - off[:, None, None], 5, axis=0); off = np.percentile((F - B)[:, 60:200, 40:75].reshape(len(F), -1), 15, axis=1)
    j = np.argmin(B[:, 30:75], 1) + 30; ramp = np.stack([np.where(np.arange(B.shape[1]) > j[r], B[r] - B[r, j[r]], 0) for r in range(len(B))]); ramp = cv2.GaussianBlur(np.maximum.accumulate(np.clip(ramp, 0, None), 1).astype('f4'), (0, 0), 1.5)
    D = np.array([[403.1 - 17.25 * k, 121 - 13.45 * k] for k in range(-1, 9)]); X, Y = np.meshgrid(np.arange(x0, x1, 1.) - REF[0], np.arange(y0, y1, 1.) - REF[1]); O = np.zeros((N, y1 - y0, x1 - x0), 'f4')
    for t in range(N):
        im = np.clip(np.array(S[t, y0:y1, x0:x1]), .02, 1); m = np.zeros(im.shape, 'u1')
        for u in range(max(t - 2, 0), min(t + 3, N)): c, q = np.cos(th[u]), np.sin(th[u]); d = D - U[u]; [cv2.circle(m, (int(round(c * a + q * b + REF[0] - x0)), int(round(-q * a + c * b + REF[1] - y0))), 6, 255, -1) for a, b in d]
        g = cv2.inpaint((im * 255).astype('u1'), m, 3, cv2.INPAINT_TELEA).astype('f4') / 255; g = np.where(cv2.dilate(m, np.ones((3, 3))) > 0, g, im); c, q = np.cos(th[t]), np.sin(th[t])
        O[t] = np.log(cv2.GaussianBlur(g.astype('f4'), (0, 0), .8)) - cv2.remap(ramp, (c * X - q * Y + U[t, 0] - fx).astype('f4'), (q * X + c * Y + U[t, 1] - fy).astype('f4'), cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)
    np.save(f'{DATA}/lipflat.npy', O); print('brightness slope at the height of the lips (log units, every 6 px from the film column 360)', ramp[60:64, 40:100:6].mean(0).round(2))
def block(a):
    """Evidence for an edge along every ray, -1 to 1."""
    cv2.setNumThreads(1); P = np.load(f'{DATA}/lipflat.npy', mmap_mode='r'); L = median_filter(np.load(f'{DATA}/soft.npz')['Linc'], (3, 1)); E = []
    for t in range(*a):
        g = cv2.GaussianBlur(np.array(P[t]), (0, 0), .7); at = lambda x, y: map_coordinates(g, [y - BOX[2], x - BOX[0]], order=1, mode='nearest'); e = []
        for cen, an, far in ((CU, AU, .5 * (AU > -60)), (L[t] + OL, AL, 0 * AL)): e.append(evidence(sum(at(cen[0] + RL * np.cos(b), cen[1] - RL * np.sin(b)) for b in (np.radians(an)[:, None] + np.radians(1.2) * d for d in range(-2, 3))) / 5, noise=.02, out=far) * 2 - 1)
        e[0][:, :4] = -1.; pr = np.stack([sum(at(L[t, 0] + CX, np.full(len(CX), L[t, 1] + y + d)) for d in (-1, 0, 1)) / 3 for y in CY]); e.append(np.pad(evidence(pr, noise=.02) - .01 * np.clip(np.abs(CX - 13) - 9, 0, 20) ** 2, ((0, 0), (0, len(RL) - len(CX))), constant_values=-20.) * 2 - 1); E.append(np.concatenate(e))
    return np.array(E, 'f4')
def choose(E, W, passes=3, pen=.012, cap=1., var=.985, q=.3):
    """Candidates chosen along the contour, then smoothed over the film, then chosen again near the smoother's prediction. The cost of leaving the prediction grows with distance in units of its uncertainty and levels off at `cap`."""
    u, l = len(AU), len(AL); part = [slice(0, u), slice(u, u + l), slice(u + l, None)]; off = np.r_[np.full(u + l, RL[0]), np.full(len(CY), CX[0])]; N, g = len(E), np.arange(E.shape[2]); pick = lambda A, i: np.take_along_axis(A, np.clip(i, 0, E.shape[2] - 1)[..., None], 2)[..., 0]
    i = np.concatenate([trace(E[:, s], (.002, .004, .004), pen=pen, cap=2.)[0] for s in part], 1).astype(int); Y = i + off; mu = np.median(Y, 0)
    for n in range(passes + 1):
        st = pick(E, i); d = np.clip(Y - mu, -25, 25); w, V = np.linalg.eigh(d.T @ d / N); o = np.argsort(w)[::-1]; m = int(np.searchsorted(np.cumsum(w[o]) / w.sum(), var)) + 1; R = (1. + 5. ** 2 * np.clip(1 - st, 0, 2) ** 2) / W[:, None]; Z, sd, wt, ll = kalman(Y, R, mu, V[:, o[:m]], q)
        if n == passes: return Z, sd, Y, st, m
        C = E - np.minimum(.3 * (g - (Z - off)[..., None]) ** 2 / (4. + sd[..., None]) ** 2, cap); i = np.stack([np.concatenate([dp(C[t, s], pen=pen, cap=2.) for s in part]) for t in range(N)]); a, b, c = pick(C, i - 1), pick(C, i), pick(C, i + 1); Y = i + off + np.clip((a - c) / (2 * (a - 2 * b + c) - 1e-6), -.5, .5)
def points(Z, L): u, l = len(AU), len(AL); a, b = np.radians(AU), np.radians(AL); C = L[:, None] + OL; return np.stack([CU[0] + Z[:, :u] * np.cos(a), CU[1] - Z[:, :u] * np.sin(a)], -1), np.stack([C[..., 0] + Z[:, u:u + l] * np.cos(b), C[..., 1] - Z[:, u:u + l] * np.sin(b)], -1), np.stack([L[:, :1] + Z[:, u + l:], L[:, 1:] + CY[None]], -1)
def opening(Z, L):
    """Smallest vertical distance between the lips (cm, negative where the outlines overlap in a closure), and the front edge of each lip (cm in front of the upper incisors)."""
    U, W, _ = points(Z, L); g = np.zeros(len(Z))
    for t in range(len(Z)):
        a, b = U[t, 2:16], W[t, 1:17]; a = a[a[:, 0] > 342]; a, b = a[np.argsort(a[:, 0])], b[np.argsort(b[:, 0])]; x = np.arange(min(349, b[-1, 0] - 4), min(372, b[-1, 0], a[-1, 0])); d = np.interp(x, b[:, 0], b[:, 1]) - np.interp(x, a[:, 0], a[:, 1]); g[t] = np.percentile(d, 10) / 28          # in front of the upper teeth
    return g, (W[..., 0].max(1) - 335) / 28, (U[..., 0].max(1) - 335) / 28
def close(Z, L, dark=-.09, most=.25):
    """Closed lips. Where they touch, the shadows of both lips overlap in a bright band that neither trace includes. If the darkest point between the lips is no darker than the lips themselves by more than
    `dark` (log units), there is no air there, and the facing edges are moved to the line between them. Returns the outline and a flag per frame."""
    P = np.load(f'{DATA}/lipflat.npy', mmap_mode='r'); U, W, _ = points(Z, L); g = opening(Z, L)[0]; Z = Z.copy(); shut = np.zeros(len(Z), bool); u, l = len(AU), len(AL); a, b = np.radians(AU), np.radians(AL)
    for t in np.where(g < most)[0]:
        p, q = U[t, 2:16], W[t, 1:17]; p = p[p[:, 0] > 342]; p, q = p[np.argsort(p[:, 0])], q[np.argsort(q[:, 0])]; x = np.arange(348, min(366, q[-1, 0] - 3, p[-1, 0] - 3)); im = np.array(P[t]); o = []
        for v in x: yu, yl = np.interp(v, p[:, 0], p[:, 1]), np.interp(v, q[:, 0], q[:, 1]); c = im[:, int(v) - BOX[0]]; o.append(c[int(min(yu, yl)) - 1:int(max(yu, yl)) + 2].min() - .5 * (c[int(yu) - 9:int(yu) - 4].mean() + c[int(yl) + 5:int(yl) + 10].mean()))
        shut[t] = len(o) > 0 and np.median(o) > dark
        if shut[t]:
            mid = lambda v: .5 * (np.interp(v, p[:, 0], p[:, 1]) + np.interp(v, q[:, 0], q[:, 1])); hi = min(p[-1, 0], q[-1, 0]) - 7
            for j in range(u):
                if 342 < U[t, j, 0] < hi and np.sin(a[j]) < -.4: Z[t, j] = max(Z[t, j], (mid(U[t, j, 0]) + .7 - CU[1]) / -np.sin(a[j]))
            for j in range(l):
                if 342 < W[t, j, 0] < hi and np.sin(b[j]) > .4: Z[t, u + j] = max(Z[t, u + j], (L[t, 1] + OL[1] - mid(W[t, j, 0]) + .7) / np.sin(b[j]))
    return Z, shut
def spread(sd, st, k=(1.4, 1., 1.4)):
    """Standard error of each point (px) from the smoother's own uncertainty and the strength of the edge; constants fitted on the tuning frames."""; return np.sqrt((k[0] * sd) ** 2 + k[1] ** 2 + (k[2] * np.clip(1 - st, 0, 2)) ** 2)
def near(p, C, u):
    """Distance from a mark to a contour, and the contour's standard error there."""
    a, d = C[:-1], np.diff(C, axis=0); s = np.clip(((p - a) * d).sum(1) / np.maximum((d ** 2).sum(1), 1e-9), 0, 1); r = np.hypot(*(a + s[:, None] * d - p).T); i = r.argmin(); return r[i], u[i] * (1 - s[i]) + u[i + 1] * s[i]
def check(Z, U, L, marks=None):
    """Distance of the outline from the marks (mm), per lip and set, and the error of the most forward point of each lip (negative: traced too short)."""
    M = json.load(open(pathlib.Path(__file__).parent / 'marks/lips.json')); M.pop('note'); A, B, _ = points(Z, L); u, l = len(AU), len(AL); R = []
    for k, m in M.items():
        t = int(k) - S0; up, lo = np.array(m['upper']), np.array(m['lower']); a = np.array([near(p, A[t], U[t, :u]) for p in up]); b = np.array([near(p, B[t], U[t, u:u + l]) for p in lo]); seen = lo[-1, 0] < lo[:, 0].max() - .1 or lo[-1, 1] >= 118
        R.append(dict(frame=int(k), name=m['name'], set=m['set'], upper=a, lower=b, front_upper=None if k == '1617' else (A[t, :, 0].max() - up[:, 0].max()) / 2.8, front_lower=(B[t, :, 0].max() - lo[:, 0].max()) / 2.8 if seen else None))
    return R
def summary(R):
    out = {}
    for s in ('tune', 'test'):
        q = [r for r in R if r['set'] == s]; o = {}
        for v in ('upper', 'lower'): e = np.concatenate([r[v] for r in q]); f = np.array([r['front_' + v] for r in q if r['front_' + v] is not None]); o[v] = dict(median=np.median(e[:, 0]) / 2.8, p90=np.percentile(e[:, 0], 90) / 2.8, within_1_se=(e[:, 0] < e[:, 1]).mean(), within_2_se=(e[:, 0] < 2 * e[:, 1]).mean(), front_bias=np.median(f), front_abs=np.median(abs(f)), front_abs_p90=np.percentile(abs(f), 90))
        out[s] = {v: {a: round(float(b), 2) for a, b in w.items()} for v, w in o.items()}
    return out
if __name__ == '__main__':
    from multiprocessing import get_context
    if sys.argv[1] == 'picture': picture()
    if sys.argv[1] == 'trace':
        N = len(np.load(f'{DATA}/soft.npz')['gap']); b = np.linspace(0, N, 25).astype(int); L = median_filter(np.load(f'{DATA}/soft.npz')['Linc'], (3, 1)); W = np.clip(np.load(f'{DATA}/quality.npz')['w'], .1, 1)
        with get_context('spawn').Pool(4) as pool: E = np.concatenate(pool.map(block, list(zip(b[:-1], b[1:])), chunksize=1))
        Z, sd, Y, st, m = choose(E, W); Z, shut = close(Z, L); np.savez(f'{DATA}/lip_outline.npz', shut=shut, Z=Z.astype('f4'), sd=sd.astype('f4'), raw=Y.astype('f4'), edge=st.astype('f4'), se=spread(sd, st).astype('f4'), L=L, OL=OL); print('modes', m, 'raw minus smoothed, px median abs', np.median(np.abs(Y - Z)).round(2), 'standard error px', np.median(spread(sd, st)).round(2))
    if sys.argv[1] == 'check':
        q = np.load(f'{DATA}/lip_outline.npz'); R = check(q['Z'], q['se'], q['L']); S = summary(R); [print(s, v, S[s][v]) for s in S for v in S[s]]; [print(r['frame'], r['name'], r['set'], *[f"{v} {np.median(r[v][:, 0]) / 2.8:.1f} max {r[v][:, 0].max() / 2.8:.1f} front {'-' if r['front_' + v] is None else round(r['front_' + v], 1)}" for v in ('upper', 'lower')]) for r in R]
        g, xl, xu = opening(q['Z'], q['L']); from film.fit_controller import EV, LAG_S; tm = (np.arange(len(g)) + S0) / 30.005; print('lip opening (cm) at labial closures and vowels', end=': ')
        for e, l in zip(EV, LAG_S): k = np.abs(tm + l - e['t_v'] * .001) < .05; c = (tm + l > (e.get('clo') or 1e9) * .001 + .02) & (tm + l < e['v_on'] * .001 - .05); print(e['item'], 'vowel %.2f' % g[k].mean(), 'closure %.2f' % g[c].min() if c.any() and 'p' in e['item'] else '', end='; ')
        json.dump(dict(summary=S, frames=[dict(r, upper=np.round(r['upper'][:, 0] / 2.8, 2).tolist(), lower=np.round(r['lower'][:, 0] / 2.8, 2).tolist()) for r in R]), open('results/lips.json', 'w'), indent=1, ensure_ascii=False, default=float)
