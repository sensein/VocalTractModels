"""Velum as a shape that can rise, bend, and shorten: its rear and front edges are traced together, row by row, and its tip is a moving point.

Both edges are found on the combined frames (steady.py) by dynamic programming over the rows, with the rear edge and the thickness as the state.
The tip is where the bright band ends above the darker space over the tongue. A Kalman smoother in a few shape modes then follows the shape through
the film, with less weight on frames of poor quality and on rows without a visible edge. In the nasopharynx, the darkness of the airway between the
velum and the wall gives its width, which reaches zero when the port is shut."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.curves import *; from film import track_tongue as TT; import cv2; from scipy.ndimage import gaussian_filter, gaussian_filter1d
VY = np.arange(28, 128, 2); BASE = np.round(np.interp(VY, [28, 60, 90, 110, 127], [113, 113, 117, 122, 133])).astype(int); DR = np.arange(-12, 23); TH = np.arange(6, 30); X0, X1, Y0, Y1 = 78, 190, 8, 140
def frames():
    S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); V = np.array(S[:, Y0 - 8 if Y0 > 8 else 0:Y1 + 20, X0 - 30:X1 + 30], 'f4'); o = Y0 - 8 if Y0 > 8 else 0
    V = np.stack([cv2.GaussianBlur(v, (0, 0), .9) - cv2.GaussianBlur(v, (0, 0), 16) for v in V]); return V[:, Y0 - o:Y1 - o, 30:30 + X1 - X0]
def edges(V, n=4, s=.030):
    """Brightness step at each position, lighter to the right (rear edge) and lighter to the left (front edge), averaged over 5 rows."""
    c = np.cumsum(np.pad(V, ((0, 0), (0, 0), (1, 0))), 2); m = lambda i: (c[..., i + n] - c[..., i]) / n; x = np.arange(n, V.shape[2] - n); D = m(x) - m(x - n); D = np.pad(D, ((0, 0), (0, 0), (n, n))); D = uniform_filter1d(D, 5, axis=1)[:, VY - Y0]; u = lambda a, b: np.pad(m2(x + a, x + b), ((0, 0), (0, 0), (n, n))); m2 = lambda a, b: (np.take(c, np.clip(b, 0, V.shape[2]), 2) - np.take(c, np.clip(a, 0, V.shape[2]), 2)) / np.maximum(np.clip(b, 0, V.shape[2]) - np.clip(a, 0, V.shape[2]), 1); w = lambda v: np.tanh(uniform_filter1d(v, 5, axis=1)[:, VY - Y0] / .025); return np.tanh(D / s) + .5 * w(u(1, 9)), np.tanh(-D / s) + .5 * w(u(-8, 0))
def below(V, n=6, s=.025):
    """How much brighter the band is over n rows than the space under it, summed along x so that any width can be read off."""
    r = np.cumsum(np.pad(V, ((0, 0), (1, 0), (0, 0))), 1); y = VY - Y0 + 1; D = (r[:, y] - r[:, y - n]) / n - (r[:, np.minimum(y + n, V.shape[1])] - r[:, y]) / n; return np.cumsum(np.pad(D / s, ((0, 0), (0, 0), (1, 0))), 2)
def solve(Er, Ef, Tc, tg, prior=None, lam=0., pr=.10, pt=.25, cap=1.5, absent=-1.25, wt=3.):
    """Best rear edge, thickness, and last row (tip) for every frame. Er, Ef: (frames, rows, positions). Rows under the tip cost a fixed amount."""
    N = len(Er); R = BASE[:, None] + DR[None] - X0; F = R[:, :, None] + TH[None, None]; front = np.interp(VY, [44, 56], [0, 1]); C = np.zeros((N, len(VY), len(DR), len(TH)), 'f4'); n = np.arange(N); L = len(VY)
    for a in range(L): C[:, a] = -Er[:, a, R[a]][..., None] - front[a] * Ef[:, a, np.clip(F[a], 0, Ef.shape[2] - 1)] + .0025 * (TH - np.interp(VY[a], [40, 80, 120], [11, 12, 14])) ** 2
    C += .15 * np.clip(BASE[None, :, None, None] + DR[None, None, :, None] + TH[None, None, None] - tg[..., None, None] - 1, 0, 8).astype('f4')
    if prior is not None: C += lam * (np.minimum((DR[None, None] - prior[0][..., None]) ** 2, 40)[..., None] + np.minimum((TH[None, None] - prior[1][..., None]) ** 2, 40)[:, :, None])
    D = C[:, 0]; B = np.zeros((N, L, len(DR), len(TH)), 'i2'); mv = [(a, b) for a in range(-3, 4) for b in range(-2, 3)]; J, S = np.full((N, L), 1e6), np.zeros((N, L), int)
    for a in range(1, L):
        P = np.pad(D, ((0, 0), (3, 3), (2, 2)), constant_values=1e6); Q = np.stack([P[:, 3 + i:3 + i + len(DR), 2 + j:2 + j + len(TH)] + min(pr * i * i, cap) + pt * j * j for i, j in mv]); B[:, a] = Q.argmin(0); D = Q.min(0) + C[:, a]
        if VY[a] >= 96: f = np.clip(F[a], 0, Tc.shape[2] - 1); q = D - wt * np.tanh((Tc[:, a, f] - Tc[:, a, R[a]][..., None]) / (f - R[a][:, None])); q = q.reshape(N, -1); S[:, a] = q.argmin(1); J[:, a] = q[n, S[:, a]] + (L - 1 - a) * absent + (0 if prior is None else lam * np.minimum((a - prior[2]) ** 2, 40) * 6)
    e = J.argmin(1); r, h = np.zeros((N, L), int), np.zeros((N, L), int); i, j = S[n, e] // len(TH), S[n, e] % len(TH)
    for a in range(L - 1, -1, -1):
        r[:, a], h[:, a] = i, j
        if a: on = a <= e; m = np.array(mv)[B[n, a, i, j]] * on[:, None]; i, j = i + m[:, 0], j + m[:, 1]
    return r, h, e
def rows(V):
    Er, Ef = edges(V); Tc = below(V); p = None; T = np.load(f'{DATA}/tongue.npz')['r']; P = TT.points(T); tg = np.zeros((len(V), len(VY)))      # the velum lies behind the tongue surface
    for k in range(len(V)): q = P[k][TT.ANG > 100]; o = np.argsort(q[:, 1]); tg[k] = np.interp(VY, q[o, 1], q[o, 0], left=400)
    for lam in (0., .01, .02, .03):
        r, h, e = [np.concatenate(z) for z in zip(*[solve(Er[a:a + 200], Ef[a:a + 200], Tc[a:a + 200], tg[a:a + 200], None if p is None else [z[a:a + 200] for z in p], lam) for a in range(0, len(V), 200)])]
        p = [uniform_filter1d(median_filter(z.astype(float), (5, 1)), 3, axis=0) for z in (DR[r], TH[h])] + [uniform_filter1d(median_filter(e.astype(float), 7), 3)]
    R = BASE + DR[r]; F = R + TH[h]; g = lambda E, x: np.take_along_axis(E, (x - X0)[..., None], 2)[..., 0]; n = np.arange(len(V)); x0, x1 = R[n, e] - X0, F[n, e] - X0; return R.astype(float), F.astype(float), g(Er, R), g(Ef, F), e, np.tanh((Tc[n, e, x1] - Tc[n, e, x0]) / (x1 - x0))
def tip(V, R, F, e):
    """End of the bright band along its own direction: distance past the last traced row, followed through the film."""
    N = len(V); d = np.arange(-8, 19); n = np.arange(N); M = (R + F) / 2; a, b = np.maximum(e - 7, 0), e; u = np.stack([(M[n, b] - M[n, a]), (VY[b] - VY[a]).astype(float)], 1); u /= np.linalg.norm(u, axis=1)[:, None]; u = gaussian_filter1d(u, 1., axis=0); o = np.stack([M[n, b], VY[b].astype(float)], 1); v = np.stack([u[:, 1], -u[:, 0]], 1); S = np.zeros((N, len(d) + 12))
    for k in range(N): s = np.arange(-14, 25); P = o[k] + s[:, None] * u[k]; q = P[:, None] + np.arange(-3, 4)[None, :, None] * v[k]; S[k] = cv2.remap(V[k].astype('f4'), (q[..., 0] - X0).astype('f4'), (q[..., 1] - Y0).astype('f4'), cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE).mean(1)
    c = np.cumsum(np.pad(S, ((0, 0), (1, 0))), 1); j = np.arange(len(d)) + 6; E = np.tanh(((c[:, j + 1] - c[:, j - 5]) - (c[:, j + 7] - c[:, j + 1])) / 6 / .03) - .0015 * (d - 3.) ** 2; Y = o[:, None] + d[None, :, None] * u[:, None]; Vt = 2 * E[0].copy(); B = np.zeros(E.shape, int)
    for t in range(1, N): D2 = ((Y[t][:, None] - Y[t - 1][None]) ** 2).sum(-1); q = Vt[None] - np.minimum(.04 * D2, 3.); B[t] = q.argmax(1); Vt = 2 * E[t] + q[np.arange(len(d)), B[t]]
    p = np.zeros(N, int); p[-1] = Vt.argmax()
    for t in range(N - 1, 0, -1): p[t - 1] = B[t, p[t]]
    return Y[n, p], E[n, p], u
NS = 22; YT = 34.       # points per edge, from row YT to the tip
def resample(R, F, P):
    """Edges at equal steps between row YT and the tip, so that a shorter velum has the same points as a longer one."""
    s = np.linspace(0, 1, NS + 1)[:-1]; y = YT + (P[:, 1:] - YT) * s; f = lambda Z: np.stack([np.interp(a, VY, z) for a, z in zip(y, Z)]); return f(R), f(F), y
def smooth(R, F, P, er, ef, te, w, m=8, qs=(.003, .01, .03, .1)):
    """Shape through time. The variance of each point follows how clear its edge is and the quality of the frame."""
    r, f, y = resample(R, F, P); er, ef, _ = resample(np.clip(er / 1.5, 0, 1), np.clip(ef / 1.5, 0, 1), P); X = np.c_[r, f, P]; v = lambda e: 1.2 / np.clip(e, .15, 1) ** 2; top = np.interp(y, [44, 54], [9, 1]); V = np.c_[v(er), v(ef) * top, np.repeat(v(np.clip(te, 0, 1))[:, None], 2, 1) * 1.5] / np.clip(w, .1, 1)[:, None]
    ok = (te > .5) & (w > .7); mu = np.median(X[ok], 0); U, S, Vh = np.linalg.svd(np.clip(X[ok] - mu, -15, 15), full_matrices=False); B = Vh[:m].T; print('share of variance in', m, 'modes', (S[:m] ** 2 / (S ** 2).sum()).round(2)); best = None
    for q in qs:
        o = kalman(X, V, mu, B, q)
        if best is None or o[3] > best[0]: best = (o[3], q, o)
        print('process noise', q, 'log likelihood', round(o[3]))
    Z, sd = best[2][:2]; return Z[:, :NS], Z[:, NS:2 * NS], Z[:, 2 * NS:], sd, best[1]
NY = np.arange(14, 62, 2)
def port(R, F, P, wall, wy):
    """Width of the airway between wall and velum in the nasopharynx, row by row, from its darkness; the same sum in stops and fricatives is the zero."""
    S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); x = np.arange(80, 160); V = np.stack([gaussian_filter(v, (1.5, .8)) for v in np.array(S[:, 14:62, 80:160])])[:, ::2]; W = np.zeros((len(V), len(NY)))
    for k in range(len(V)):
        a = np.interp(NY, wy, wall[k]); b = np.interp(NY, np.r_[YT + (P[k, 1] - YT) * np.arange(NS) / NS], R[k])
        for j in range(len(NY)): v = V[k, j]; l = v[(x > a[j] - 9) & (x <= a[j])].max(); r = v[(x >= b[j]) & (x < b[j] + 9)].mean(); q = (x > a[j] - 3) & (x < b[j] + 1); W[k, j] = np.clip(l + (r - l) * np.clip((x[q] - a[j]) / (b[j] - a[j]), 0, 1) - v[q], 0, None).sum()
    return W
PER = .09       # summed darkness per pixel of open airway, from the frames at rest and in /n/
def surface(r, P, W, wall, wy):
    """Rear surface of the velum by row (y, x per frame): on the wall where the airway behind it is not dark, on its visible edge farther down."""
    y = np.arange(14, 128, 2); ye = YT + (P[:, 1:] - YT) * np.arange(NS)[None] / NS; X = np.stack([np.interp(y, a, b) for a, b in zip(ye, r)]); w0 = np.stack([np.interp(y, wy, w) for w in wall]); g = np.maximum(np.stack([np.interp(y, NY, w) for w in gaussian_filter1d(W, 1.5, axis=1)]) - .05, 0) / PER; b = np.interp(y, [36, 46], [1, 0]); return y, b * np.minimum(w0 + g, X) + (1 - b) * X
UX = np.arange(128, 174, 3)
def under(front, P, w):
    """Lower surface of the front part of the velum, column by column: lighter above, darker below, above the tongue. Unseen where the tongue touches it."""
    S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); V = np.stack([cv2.GaussianBlur(v, (0, 0), 1.2) for v in np.array(S[:, 0:100, 110:190], 'f4')]); c = np.cumsum(np.pad(V, ((0, 0), (1, 0), (0, 0))), 1); y = np.arange(18, 72); n = 6; D = ((c[:, y] - c[:, y - n]) - (c[:, y + n] - c[:, y])) / n; D = uniform_filter1d(D, 5, axis=2)[:, :, UX - 110].transpose(0, 2, 1); E = np.tanh(D / .03)
    T = np.load(f'{DATA}/tongue.npz')['r']; Q = TT.points(T); ty = np.zeros((len(V), len(UX)))
    for k in range(len(V)): q = Q[k][(TT.ANG > 85) & (TT.ANG < 200)]; o = np.argsort(q[:, 0]); ty[k] = np.interp(UX, q[o, 0], q[o, 1], left=99)
    E = E - .02 * np.clip(y[None, None] - ty[..., None], 0, 10) ** 2 - .0006 * (y - np.interp(UX, [128, 150, 172], [46, 44, 36])[:, None])[None] ** 2; p, e = trace(E, (.004, .01, .02), pen=.06, cap=1.5); p = y[0] + p; v = np.clip(e, .05, 1) ** 2 * w[:, None]; return gaussian_filter1d(p * v, 1., axis=0) / gaussian_filter1d(v, 1., axis=0), e
if __name__ == '__main__':
    import time; t = time.time()
    if 'rows' in sys.argv: V = frames(); R, F, er, ef, e, et = rows(V); P, te, u = tip(V, R, F, e); np.savez(f'{DATA}/velum_rows.npz', tip=P, te=te, R=R, F=F, er=er, ef=ef, e=e, et=et, y=VY); print(round(time.time() - t), 's; edge strength by row, rear', np.median(er, 0)[::6].round(2), 'front', np.median(ef, 0)[::6].round(2), 'tip row', np.percentile(VY[e], [5, 50, 95]), 'tip strength', np.percentile(et, [5, 25, 50]).round(2))
    z = np.load(f'{DATA}/velum_rows.npz'); w = np.load(f'{DATA}/quality.npz')['w']; r, f, P, sd, q = smooth(z['R'], z['F'], z['tip'], z['er'], z['ef'], z['te'], w); A = np.load(f'{DATA}/airway.npz'); f += np.interp(YT + (P[:, 1:] - YT) * np.arange(NS)[None] / NS, [60, 107], [0, 3.2]); r += np.interp(YT + (P[:, 1:] - YT) * np.arange(NS)[None] / NS, [92, 107], [0, 1.5]); P = P + [4.5, 3.5]      # the traced end lay above and behind the marks of the first set by this much (film/marks/velum.json); the second set is the test
    W = median_filter(port(r, f, P, A['wall'], A['wy']), (3, 1)); y, X = surface(r, P, W, A['wall'], A['wy']); O = np.maximum(np.percentile(W[:, NY <= 40], 25, axis=1) - .05, 0) / PER / 28; U, ue = under(f, P, w); np.savez(f'{DATA}/velum_shape.npz', under=U, under_e=ue, ux=UX, rear=r, front=f, tip=P, sd=sd, dark=W, ny=NY, te=z['te'], surf=X, sy=y, port=O, s=np.arange(NS) / NS, y0=YT); print(round(time.time() - t), 's')
