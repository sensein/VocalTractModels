"""Outline of both lips and the chin. The bright markers fixed to the film are painted out first. The upper lip is measured along rays from a
point fixed to the head, the lower lip along rays from a point that moves with the lower teeth, the chin along rows that move with them.
Each frame is measured by itself; a Kalman smoother over the film (film/curves.py) then combines the frames."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.curves import *; import cv2; from scipy.ndimage import map_coordinates
S0 = 48; REF = np.array([335., 70.]); X0, X1, Y0, Y1 = 300, 420, 10, 230
CU = np.array([346., 40.]); AU = np.arange(-146, 47, 8.); OL = np.array([17., 19.]); AL = np.arange(164, -63, -8.); CY = np.arange(44, 112, 6.); RL = np.arange(6, 48, 1.); CX = np.arange(-6, 34, 1.)
def markers(): M = np.zeros((360, 480), 'u1'); [cv2.circle(M, (int(round(403.1 - 17.25 * k)), int(round(121 - 13.45 * k))), 8, 255, -1) for k in range(-1, 9)]; return M
def block(a):
    cv2.setNumThreads(1); I = np.load(f'{DATA}/I.npy', mmap_mode='r'); R = np.load(f'{DATA}/rigid.npz'); S = np.load(f'{DATA}/soft.npz'); N = len(S['gap']); Ui = median_filter(R['Uinc'][S0:S0 + N], (3, 1)); th = np.radians(median_filter(R['hrot'][S0:S0 + N], 5)); L = median_filter(S['Linc'], (3, 1)); M = markers(); X, Y = np.meshgrid(np.arange(X0, X1, 1.), np.arange(Y0, Y1, 1.)); E = []
    for t in range(*a):
        im = cv2.inpaint((np.clip(np.array(I[t + S0]), 0, 1) * 255).astype('u1'), M, 3, cv2.INPAINT_TELEA).astype('f4') / 255; c, q = np.cos(th[t]), np.sin(th[t]); dx, dy = X - REF[0], Y - REF[1]; g = cv2.GaussianBlur(cv2.remap(im, (c * dx - q * dy + Ui[t, 0]).astype('f4'), (q * dx + c * dy + Ui[t, 1]).astype('f4'), cv2.INTER_LINEAR), (0, 0), 1.); k = 4
        def fall(px, py): P = map_coordinates(g, [py - Y0, px - X0], order=1, mode='nearest'); C = np.cumsum(np.pad(P, ((0, 0), (1, 0))), 1); i = np.arange(k, P.shape[1] - k); return np.tanh((((C[:, i] - C[:, i - k]) - (C[:, i + k] - C[:, i])) / k) / .035)
        rr = np.arange(RL[0] - k, RL[-1] + k + 1); e = []
        for cen, an in ((CU, AU), (L[t] + OL, AL)): a_ = np.radians(an)[:, None]; e.append(fall(cen[0] + rr * np.cos(a_), cen[1] - rr * np.sin(a_)))
        xx = np.arange(CX[0] - k, CX[-1] + k + 1); e.append(np.pad(fall(np.tile(L[t, 0] + xx, (len(CY), 1)), np.tile((L[t, 1] + CY)[:, None], (1, len(xx)))), ((0, 0), (0, len(RL) - len(CX))), constant_values=-1.)); E.append(np.concatenate(e))
    return np.array(E, 'f4')
def points(Z, L): u, l = len(AU), len(AL); a, b = np.radians(AU), np.radians(AL); C = L[:, None] + OL; return np.stack([CU[0] + Z[:, :u] * np.cos(a), CU[1] - Z[:, :u] * np.sin(a)], -1), np.stack([C[..., 0] + Z[:, u:u + l] * np.cos(b), C[..., 1] - Z[:, u:u + l] * np.sin(b)], -1), np.stack([L[:, :1] + Z[:, u + l:], L[:, 1:] + CY[None]], -1)
def opening(Z, L):
    """Smallest vertical distance between the lips (cm, negative where the outlines overlap in a closure), and the front edge of each lip (cm in front of the upper incisors)."""
    U, W, _ = points(Z, L); x = np.arange(326, 368.); g = np.zeros(len(Z)); up = slice(2, 14); lo = slice(1, 17)
    for t in range(len(Z)): a, b = U[t, up], W[t, lo]; i, j = np.argsort(a[:, 0]), np.argsort(b[:, 0]); k = (x > max(a[:, 0].min(), b[:, 0].min())) & (x < min(a[:, 0].max(), b[:, 0].max())); d = np.interp(x[k], b[j, 0], b[j, 1]) - np.interp(x[k], a[i, 0], a[i, 1]); g[t] = np.percentile(d, 10) / 28 if len(d) else np.nan
    return g, (W[..., 0].max(1) - 335) / 28, (U[..., 0].max(1) - 335) / 28
if __name__ == '__main__':
    from multiprocessing import get_context
    S = np.load(f'{DATA}/soft.npz'); N = len(S['gap']); b = np.linspace(0, N, 25).astype(int); L = median_filter(S['Linc'], (3, 1))
    with get_context('spawn').Pool(4) as pool: E = np.concatenate(pool.map(block, list(zip(b[:-1], b[1:])), chunksize=1))
    u, l = len(AU), len(AL); part = [slice(0, u), slice(u, u + l), slice(u + l, None)]; off = np.r_[np.full(u + l, RL[0]), np.full(len(CY), CX[0])]
    E[:, part[2]] -= .02 * np.clip(np.abs(np.r_[CX, np.full(len(RL) - len(CX), 99.)] - 13) - 9, 0, 20) ** 2          # the chin's skin lies in front of the bone
    raw = np.concatenate([np.stack([dp(e, pen=.05, cap=2.) for e in E[:, s]]) for s in part], 1); st = np.take_along_axis(E, raw[..., None], 2)[..., 0]; Y = raw + off
    trk = np.concatenate([trace(E[:, s], (.004, .01, .02), pen=.05, cap=2.)[0] for s in part], 1) + off; mu = np.median(trk, 0); d = np.clip(trk - mu, -15, 15); w, V = np.linalg.eigh(d.T @ d / N); o = np.argsort(w)[::-1]; m = int(np.searchsorted(np.cumsum(w[o]) / w.sum(), .95)) + 1; B = V[:, o[:m]]; R = (1.2 ** 2 + 6. ** 2 * np.clip(1 - st, 0, 2) ** 2) / np.clip(np.load(f'{DATA}/quality.npz')['w'], .1, 1)[:, None]
    if '--tune' in sys.argv: print('modes', m, {q: round(kalman(Y[:700], R[:700], mu, B, q, passes=1)[3]) for q in (.003, .01, .03, .1, .3)})
    Z, sd, wt, ll = kalman(Y, R, mu, B, .1); np.savez(f'{DATA}/lip_outline.npz', Z=Z.astype('f4'), sd=sd.astype('f4'), raw=Y.astype('f4'), edge=st.astype('f4'), L=L); print('modes', m, 'raw minus smoothed, px median abs', np.median(np.abs(Y - Z)).round(2), 'share of measurements given under a third of full weight', (wt < .4).mean().round(3), 'sd px', np.median(sd).round(2), 'frame to frame change px raw', np.abs(np.diff(Y, axis=0)).mean().round(2), 'smoothed', np.abs(np.diff(Z, axis=0)).mean().round(2))
    print('lip opening at labial closures and vowels', end=': '); g, xl, xu = opening(Z, L); from film.fit_controller import EV, LAG_S; tm = (np.arange(N) + S0) / 30.005
    for e, l in zip(EV, LAG_S):
        k = np.abs(tm + l - e['t_v'] * .001) < .05; c = (tm + l > (e.get('clo') or 1e9) * .001 + .02) & (tm + l < e['v_on'] * .001 - .05); print(e['item'], 'vowel %.2f' % g[k].mean(), 'closure %.2f' % g[c].min() if c.any() and 'p' in e['item'] else '', end='; ')
