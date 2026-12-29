"""The tongue as one free contour: root, back, blade, tip, and the underside of the tip where it shows.

Points are spaced along the contour itself, and each may move only along the local normal, so that the line can bend back on itself at the tip.
No center, disk, arc, or palate rule shapes it. Along each normal a small network scores where the surface is, from the brightness of the single
frame, the two frames beside it, and the brightness above the level of air at that place. It learns from points marked by an AI system
(film/marks/tongue_free.json, tongue_fast.json, rear_tongue.json) in five parts by event, and every part is scored with weights learned without it.
The best line through the scores is found, the normals are taken again, and this is repeated. free_contour.py air | learn | trace"""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from scipy.ndimage import map_coordinates, distance_transform_edt
from film.layers import BOX
S0 = 48; HERE = pathlib.Path(__file__).parent; X0, Y0 = BOX[:2]; NF = 5; STEP = 3.; REACH = 14; HALF = 10; OFF = np.arange(-REACH - HALF, REACH + HALF + 1.); NS = 2 * REACH + 1; HID = 48
def air():
    """Mean brightness of every pixel in the frames where the earlier trace has air there; the skull and jaw layers are already subtracted."""
    import film.outline as O; R = np.load(f'{DATA}/single.npy', mmap_mode='r'); N, h, w = R.shape; s, n = np.zeros((h, w)), np.zeros((h, w)); G = np.zeros((N, h, w), 'f4')
    for k in range(N):
        G[k] = cv2.GaussianBlur(np.array(R[k]), (0, 0), 1.); P = O.TP0[k][:O.NT0[k]]; m = np.zeros((h, w), 'u1'); cv2.fillPoly(m, [np.round(np.vstack([P, [[P[-1, 0], 130.]], [[P[0, 0] + 60, h + Y0]], [[P[0, 0], h]]]) - [X0, Y0]).astype('i4')], 1)
        if 60 <= k < N - 10: a = distance_transform_edt(1 - m) > 4; s += np.where(a, G[k], 0); n += a
    A = np.where(n > 15, s / np.maximum(n, 1), 0); np.savez(f'{DATA}/air.npz', A=A.astype('f4'), seen=n > 15); np.save(f'{DATA}/single_s1.npy', G)
def resample(P, step=STEP, n=None):
    P = np.asarray(P, float); s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; n = n or max(int(round(s[-1] / step)) + 1, 4); u = np.linspace(0, s[-1], n); return np.c_[np.interp(u, s, P[:, 0]), np.interp(u, s, P[:, 1])]
def normals(P, w=2):
    Q = np.pad(P, ((w, w), (0, 0)), mode='reflect', reflect_type='odd'); t = Q[2 * w:] - Q[:-2 * w]; t /= np.hypot(*t.T)[:, None] + 1e-9; return t, np.c_[t[:, 1], -t[:, 0]]          # tangent toward the tip, normal out of the tongue
def look(G, A, k, P, t, n):
    """Brightness along the normals (points, offsets, channels). Offsets grow outward."""
    H = P[:, None] + OFF[None, :, None] * n[:, None]; c = lambda a, d=0.: map_coordinates(a, [H[..., 1] + d * t[:, None, 1] - Y0, H[..., 0] + d * t[:, None, 0] - X0], order=1, mode='nearest'); N = len(G); g0 = G[k]
    return np.stack([c(g0), c(g0, -2.5), c(g0, 2.5), c(G[max(k - 1, 0)]), c(G[min(k + 1, N - 1)]), c(g0) - c(A)], -1).astype('f4') / .08
def inputs(V, P, t, n):
    """One feature vector for every candidate shift of every point."""
    i = np.arange(NS)[:, None] + np.arange(2 * HALF + 1)[None]; F = V[:, i][:, :, ::1]; q = P[:, None] + (np.arange(NS) - REACH)[None, :, None] * n[:, None]; g = np.concatenate([(q - [250, 70]) / 40, np.broadcast_to(t[:, None], q.shape)], -1); F = np.tanh(F * .7); return np.concatenate([F.reshape(len(P), NS, -1), g], -1).astype('f4')
NI = (2 * HALF + 1) * 6 + 4
def net(w, x): h = np.tanh(x @ w['a'] + w['b']); return (h @ w['c'])[..., 0] + 0.
def marks():
    """Marked lines (frame, points in order from root to tip or underside, event)."""
    out = []; J = json.load(open(HERE / 'marks/tongue_free.json'))['frames']; out += [(int(f) - S0, np.array(p['line']), 'free') for f, p in J.items()]
    for f, m in json.load(open(HERE / 'marks/tongue_fast.json'))['frames'].items(): out += [(int(f) - S0, np.array(m[s]), 'fast' if m['set'] != 'final' else 'final') for s in ('front', 'rear') if len(m[s]) > 2]
    for f, m in json.load(open(HERE / 'marks/rear_tongue.json')).items():
        if f != 'note' and m.get('tongue'): p = np.array(m['tongue'], float); out.append((int(f) - S0, p if p[0, 1] > p[-1, 1] else p[::-1], 'rear'))
    return out
def fold(k): return (k // 25) % NF          # frames within 0.8 s share a part
def learn_one(f):
    """Weights learned without part f (f = NF: all). The marked line is moved and bent at random, and the network has to find the way back."""
    import jax, jax.numpy as jnp; G = np.load(f'{DATA}/single_s1.npy', mmap_mode='r'); A = np.load(f'{DATA}/air.npz')['A']; rng = np.random.default_rng(f); X, Y, W = [], [], []
    for k, p, kind in marks():
        if kind == 'final' or (f < NF and fold(k) == f): continue
        P = resample(p, 1.); tt, nn = normals(P, 3)
        for r in range(14 if kind == 'free' else 8):
            i = np.arange(rng.integers(0, 6), len(P), 6); u = i / 25.; d = 5 * rng.normal() + sum(rng.normal() * 3.5 / (j + 1) * np.sin(u * (j + 1) + rng.uniform(0, 6.3)) for j in range(4)); d = np.clip(d, -REACH + 2, REACH - 2) if rng.random() < .85 else np.zeros(len(i)); a = rng.normal() * .15; Q = P[i] - d[:, None] * nn[i]; t, n = tt[i], nn[i]; c, s = np.cos(a), np.sin(a); M = np.array([[c, -s], [s, c]]); t, n = t @ M.T, n @ M.T; e = d / np.cos(a); X.append(inputs(look(G, A, k, Q, t, n), Q, t, n)); Y.append(e); W.append(np.full(len(i), 1.))
    X, Y = np.concatenate(X), np.concatenate(Y); g = np.arange(NS) - REACH; T = np.exp(-.5 * ((g[None] - Y[:, None]) / 1.3) ** 2); T /= T.sum(1, keepdims=True) + 1e-9; X, T = jnp.array(X), jnp.array(T.astype('f4')); key = jax.random.PRNGKey(f); a, b = jax.random.split(key); w = dict(a=jax.random.normal(a, (NI, HID)) * .5 / NI ** .5, b=jnp.zeros(HID), c=jax.random.normal(b, (HID, 1)) * .1)
    def loss(w, x, y, k): x = x * jax.random.bernoulli(k, .9, (len(x), 1, x.shape[2])); s = (jnp.tanh(x @ w['a'] + w['b']) @ w['c'])[..., 0]; return -(y * jax.nn.log_softmax(s)).sum(1).mean() + 3e-4 * (w['a'] ** 2).sum() + 3e-4 * (w['c'] ** 2).sum()
    m = jax.tree.map(jnp.zeros_like, w); v = jax.tree.map(jnp.zeros_like, w); n = 2500
    @jax.jit
    def step(w, m, v, i, k): j, d = jax.random.split(k); q = jax.random.randint(j, (256,), 0, len(X)); l, g = jax.value_and_grad(loss)(w, X[q], T[q], d); m = jax.tree.map(lambda a, b: .9 * a + .1 * b, m, g); v = jax.tree.map(lambda a, b: .999 * a + .001 * b * b, v, g); s = 4e-3 * .5 * (1 + jnp.cos(jnp.pi * i / n)) + 1e-5; return jax.tree.map(lambda p, a, b: p - s * (a / (1 - .9 ** (i + 1))) / (jnp.sqrt(b / (1 - .999 ** (i + 1))) + 1e-8), w, m, v), m, v, l
    for i in range(n): w, m, v, l = step(w, m, v, float(i), jax.random.PRNGKey(1000 * f + i))
    print('part', f, len(X), 'loss', round(float(l), 3), flush=True); return {a: np.array(b) for a, b in w.items()}
def apex(P):
    """The tip: the corner where the front face and the underside meet, the farthest point forward and down."""
    return int(np.argmax(np.where(P[:, 0] > P[:, 0].max() - 30, .6 * P[:, 0] + P[:, 1], -1e9)))
def follow(S, bend, rng_=REACH, tie=None, w=0.):
    """Best shifts along the contour for scores S (points, shifts): neighboring points may differ by up to 3 px at a cost. tie: preferred shift with weight w."""
    n, m = S.shape; g = np.arange(NS) - REACH; S = S - S.max(1, keepdims=True); S = np.where(abs(g) > rng_, -50., S)
    if tie is not None: S = S - np.minimum(.5 * w[:, None] * (g[None] - tie[:, None]) ** 2, 12.)
    d = np.arange(-3, 4); C = S[0].copy(); B = np.zeros((n, m), int)
    for i in range(1, n):
        Q = np.stack([np.concatenate([np.full(max(-j, 0), -1e9), C[max(j, 0):m + min(j, 0)], np.full(max(j, 0), -1e9)]) for j in d]) - bend * (np.abs(d) ** 1.5)[:, None]; b = Q.argmax(0); C = Q[b, np.arange(m)] + S[i]; B[i] = np.arange(m) + d[b]
    p = np.zeros(n, int); p[-1] = C.argmax()
    for i in range(n - 1, 0, -1): p[i - 1] = B[i, p[i]]
    return g[p]
CEN = np.array([215., 128.])
def outside_palate():
    """How far (px) every pixel lies beyond the hard palate and upper incisors. The tongue can't be there; nothing else is asked of it, so it may touch or not."""
    import film.outline as O; h, w = 300, 260; m = np.zeros((h, w), 'u1'); P = resample(O.HARD, 1.); cv2.fillPoly(m, [np.round(np.vstack([P, [[P[-1, 0], -40.]], [[P[0, 0], -40.]]]) - [X0, Y0]).astype('i4')], 1); return distance_transform_edt(m).astype('f4')
def film_edge(k, x):
    """Upper edge of the film in frame k, in head coordinates, at columns x. The head tilts up in /i/, /k/, and /g/, and the top of the palate leaves the picture."""
    import film.overlay as V; y = np.arange(-20, 60, 1.); q = V.raw(np.c_[np.repeat(x, len(y)), np.tile(y, len(x))], k)[:, 1].reshape(len(x), -1) >= 3; return y[q.argmax(1)]
EXT = 18.          # the upper line is carried on past the tip by this much, and cut at the tip afterwards (px)
AT = np.array([[19., -21.6], [-17., 11.1], [-25.7, 25.]])          # where the marked tips lie, seen from the end of the earlier trace: constant and dependence on its last direction (spread 3.5 px)
def tip_guess(k, O):
    P = O.TP0[k][:O.NT0[k]]; t = P[-1] - P[-4]; t = t / np.hypot(*t); return P[-1] + np.array([1., *t]) @ AT
def start(k, O):
    """First guess of the upper line: the earlier trace up to its front, then to where the tip is expected, and on past it."""
    P = O.TP0[k][:O.NT0[k]]; a = tip_guess(k, O); n = max(len(P) - 1, 4); q = np.r_[0, np.cumsum(np.hypot(*np.diff(P[::-1], axis=0).T))][::-1]; P = P[q > 9]; d = a - P[-1]; return np.vstack([P, a, a + EXT * d / np.hypot(*d)])
def cut(P, a, step=STEP): return P[:np.hypot(*(P - a).T).argmin() + int(round(EXT / step)) + 1]
def smooth_line(P, lam):
    """Penalized second differences, points spaced evenly."""
    n = len(P); D = np.diff(np.eye(n), 2, axis=0); return np.linalg.solve(np.eye(n) + lam * D.T @ D, P)
def bend_weight(P, loose=1.):
    """How stiff the upper line is at each inner point: stiff over the back and middle, softer on the blade, softest where it turns down at the front. From the distance to its end (px)."""
    q = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; return (loose * np.interp(q - q[-1] + EXT, (-172, -117, -67, -40, -27, -18, -8, 0), (30., 60., 15., 1.5, .2, .2, .6, 2.)))[1:-1]
LEN = 27.; PHI = np.radians(np.arange(-1, 84, 7.)); BACK = np.arange(4., LEN, 3.8); PRIOR = (np.radians(38.), np.radians(14.), 4.5)          # underside: length, angles tried, points on it (px); usual angle and its spread, spread of the tip around its expected place (px)
def corner(P, score, at):
    """Where the upper line ends in the tip, and the direction of the underside from there: every place on the last part of the line and every
    angle is tried, and the evidence for an edge is summed over the front face up to the tip and over the underside. score gives log odds of an edge."""
    L = resample(P, 1.5); q = 1.5 * np.arange(len(L)); t, n = normals(L, 3); i0 = max(len(L) - 24, 5); f = np.cumsum(np.clip(score(L[i0:], t[i0:], n[i0:]), -1.5, 3) * .5); I = np.arange(i0 + 2, len(L), 1); d = -np.stack([np.cos(PHI), np.sin(PHI)], -1); H = L[I][:, None, None] + BACK[None, None, :, None] * d[None, :, None]; T = np.broadcast_to(d[None, :, None], H.shape); M = np.stack([T[..., 1], -T[..., 0]], -1); u = np.clip(score(H.reshape(-1, 2), T.reshape(-1, 2), M.reshape(-1, 2)), -1.5, 3).reshape(H.shape[:3]).sum(2)
    c = (L[I - 2] - L[I]); face = np.arctan2(-c[:, 1], -c[:, 0]) % (2 * np.pi); wedge = face[:, None] - PHI[None]; J = f[2:][:, None] + u - .5 * ((PHI[None] - PRIOR[0]) / PRIOR[1]) ** 2 - .5 * (((L[I] - at) ** 2).sum(1)[:, None] / PRIOR[2] ** 2) - 20 * (wedge < np.radians(12)); a, b = np.unravel_index(J.argmax(), J.shape); w = np.exp(J - J.max()); w /= w.sum(); sa = np.sqrt((w.sum(1) * (q[I] - q[I[a]]) ** 2).sum()); return L[:I[a] + 1], d[b], sa, J.max()
def settle(P, d, v, n, lam):
    """Weighted smoothing: points with an unsure position (variance v) give way to the stiffness of the line."""
    m = len(P); D = np.diff(np.eye(m), 2, axis=0); W = 1 / (v + 1.); return np.linalg.solve(np.diag(W) + D.T @ (lam[:, None] * D), W[:, None] * (P + d[:, None] * n))
def measure(S, d, w):
    """Mean and variance of the position near the chosen shifts, from the scores."""
    g = np.arange(NS) - REACH; q = np.exp(S - S.max(1, keepdims=True)); q = q / q.sum(1, keepdims=True) + 1e-3; q = q * np.exp(-.5 * ((g[None] - d[:, None]) / w) ** 2); q /= q.sum(1, keepdims=True); m = (q * g).sum(1); return m, (q * (g - m[:, None]) ** 2).sum(1)
def rear_weight(P): d = P - CEN; a = np.degrees(np.arctan2(-d[:, 1], d[:, 0])) % 360; return np.clip((a - 112) / 20, 0, 1) * (a < 300)          # 1 on the root and back, where the earlier trace was checked
def longer(P, i=None):
    """The upper line of a finished contour, carried on past the tip."""
    U = P[:(apex(P) if i is None else i) + 1]; d = U[-1] - U[max(len(U) - 4, 0)]; d = d / np.hypot(*d) * .8 + np.array([-.1, .4]); return np.vstack([U, U[-1] + EXT * d / np.hypot(*d)])
def frame_trace(a):
    ks, which, again = a if len(a) == 3 else (*a, None); import film.outline as O; G = np.load(f'{DATA}/single_s1.npy', mmap_mode='r'); A = np.load(f'{DATA}/air.npz')['A']; Z = np.load(f'{DATA}/free_w.npz'); W = [{q: Z[f'{i}_{q}'] for q in 'abc'} for i in range(NF + 1)]; out = {}
    OUT = outside_palate(); XE = np.arange(170, 325, 8.)
    def limits(S, P, n, e):
        """Positions beyond the palate are ruled out, and positions above the film's edge say nothing."""
        q = P[:, None] + (np.arange(NS) - REACH)[None, :, None] * n[:, None]; o = map_coordinates(OUT, [q[..., 1] - Y0, q[..., 0] - X0], order=1, mode='nearest'); off = q[..., 1] < np.interp(q[..., 0], XE, e, left=-99, right=-99) + 2; S = np.where(off, np.median(S, 1, keepdims=True), S); return S - 1.5 * np.maximum(o - .5, 0)
    def fit(k, w, P0, R0, steps):
        P = resample(P0); at = tip_guess(k, O); e = film_edge(k, XE)
        for r, bend, wide in steps:
            t, n = normals(P); S = limits(net(w, inputs(look(G, A, k, P, t, n), P, t, n)), P, n, e); g = rear_weight(P); j = np.array([np.argmin(np.hypot(*(R0 - p).T)) for p in P]); tie = ((R0[j] - P) * n).sum(1); gi = np.arange(NS) - REACH
            S = S - S.max(1, keepdims=True) - np.minimum(.5 * (g * .4)[:, None] * (gi[None] - tie[:, None]) ** 2, 12.); d = follow(S, bend, r); m, v = measure(S, d, wide); P = cut(resample(settle(P, m, v, n, bend_weight(P))), at)
        t, n = normals(P); S = limits(net(w, inputs(look(G, A, k, P, t, n), P, t, n)), P, n, e); return P, S[:, REACH - 1:REACH + 2].max(1)
    def finish(k, w, P):
        """The corner at the tip and the underside, on the upper line that fits best."""
        e = film_edge(k, XE); at = tip_guess(k, O)
        def odds(P, t, n): S = limits(net(w, inputs(look(G, A, k, P, t, n), P, t, n)), P, n, e); m = S.max(1); return S[:, REACH - 1:REACH + 2].max(1) - m - np.log(np.exp(S - m[:, None]).sum(1)) + np.log(NS)
        U, back, along, _ = corner(P, odds, at); P = resample(np.vstack([U, U[-1] + LEN * back])); P[np.hypot(*(P - U[-1]).T).argmin()] = U[-1]
        t, n = normals(P); S = limits(net(w, inputs(look(G, A, k, P, t, n), P, t, n)), P, n, e); m, v = measure(S - S.max(1, keepdims=True), np.zeros(len(P)), 4.); c = np.hypot(*(P - U[-1]).T); v = v + along ** 2 * np.exp(-.5 * (c / 5) ** 2); return P, np.sqrt(v), S[:, REACH - 1:REACH + 2].max(1), int(np.hypot(*(P - U[-1]).T).argmin())
    long = ((14, .10, 8.), (10, .12, 6.), (8, .15, 5.), (6, .15, 4.), (5, .15, 4.))
    for k in ks:
        w = W[NF if which == 'all' else fold(k)]; P0 = start(k, O); R0 = resample(P0, .5); C = [fit(k, w, P0, R0, long)]
        if again is not None: C += [fit(k, w, longer(again[j], TIP), R0, long) for j in (k - 1, k, k + 1) if 0 <= j < len(again)]
        P = cut(C[0][0], tip_guess(k, O))[:-6]; i = np.where((P[:, 0] > 200) & (P[:, 0] < P[-1, 0] - 25))[0]
        if len(i) > 4: C.append(fit(k, w, longer(np.vstack([P[:i[0]], P[i[-1] + 1:]]), i[0] + len(P) - i[-1] - 2), R0, long))          # the hidden middle drawn straight, as a second guess
        q = [c[1].mean() for c in C]; out[k] = finish(k, w, C[int(np.argmax(q))][0]) + (q,)
    return out
def error(P, m, thick=None):
    """Distance from marked points to the line, px."""
    R = resample(P, .25); return np.array([np.hypot(*(R - p).T).min() for p in m])
NB, NT_, TIP = 24, 22, 39          # nodes: evenly over the root and back up to 80 px (2.9 cm) before the tip, then 16 up to the tip and 6 under it, closer together
def nodes(P, sd, score=None, i=None):
    """The same uneven set of points on every contour, so that they can be compared between frames: positions and their standard errors (px)."""
    q = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; i = apex(P) if i is None else i; T = q[i]; u = np.r_[np.linspace(0, T - 80, NB, endpoint=False), T - 80 + 80 * np.linspace(0, 1, 16) ** .8, T + np.linspace(4, 30, 6)]; return np.c_[np.interp(u, q, P[:, 0]), np.interp(u, q, P[:, 1])], np.interp(u, q, sd) + np.maximum(u - q[-1], 0) * .5
SURE = ((0., 1.2, 1.6, 2., 2.5, 3., 4., 6.), (.9, 1., 1.3, 2., 3., 4.2, 6., 10.))          # spread of the scores against the size of the error on held-out marks (68%), px
def tidy(X, SD, mo, nm=24, q0=.01, q1=5., rounds=3):
    """Join the frames. Shape components from all frames, points weighted by how sure they are, then a random walk whose steps grow with the change in
    the picture. A clear point stays where its own frame puts it; an unsure or outlying one leans on the rest of the contour and on the neighboring frames."""
    from film.track_fast import solve, smooth; N = len(X); Y0 = X.reshape(N, -1); V0 = np.interp(SD, *SURE) ** 2; V = V0.copy(); two = lambda v: np.repeat(v[:, :, None], 2, 2).reshape(N, -1); use = np.arange(60, N - 5); Y = Y0.copy()
    mu = np.median(Y[use], 0)
    for it in range(6): B = np.linalg.svd(Y[use] - mu, full_matrices=False); B = (B[2][:nm] * (B[1][:nm, None] / np.sqrt(len(use)))).T; z, C = solve(Y0, two(V), mu, B); Y = mu + z @ B.T; mu = Y[use].mean(0)
    for it in range(rounds):
        z, C = solve(Y0, two(V), mu, B); z, C = smooth(z, C, q0 + q1 * np.minimum(mo, 3.) ** 2); Y = mu + z @ B.T; r2 = ((Y - Y0).reshape(X.shape) ** 2).sum(2) / V0; V = V0 * (1 + r2 / 4.) if it < rounds - 1 else V
    sd = np.sqrt(np.einsum('ai,kij,aj->ka', B, C, B)); return Y.reshape(X.shape), sd.reshape(X.shape), z
if __name__ == '__main__':
    if sys.argv[1] == 'air': air()
    if sys.argv[1] == 'learn':
        from multiprocessing import get_context
        with get_context('spawn').Pool(3) as p: W = p.map(learn_one, range(NF + 1), chunksize=1)
        np.savez(f'{DATA}/free_w.npz', **{f'{i}_{a}': b for i, w in enumerate(W) for a, b in w.items()})
    if sys.argv[1] == 'trace':
        from multiprocessing import get_context; from film.track_fast import motion; N = len(np.load(f'{DATA}/single_s1.npy', mmap_mode='r')); mo = motion(np.load(f'{DATA}/single.npy', mmap_mode='r'))
        for which in sys.argv[2:]:
            go_on = which.endswith('+'); which = which.rstrip('+'); Y = np.load(f'{DATA}/tongue_free_{which}.npz')['P'] if go_on else None          # all+: one more round from the present file
            for go in range(1 if go_on else 2):          # the second time, the joined contours of the frame and its neighbors are further first guesses
                with get_context('spawn').Pool(4) as p: T = {}; [T.update({k: v[:4] for k, v in d.items()}) for d in p.map(frame_trace, [(list(range(i, N, 32)), which, Y) for i in range(32)], chunksize=1)]
                Q = [nodes(*T[k]) for k in range(N)]; X, SD = np.array([a for a, b in Q]), np.array([b for a, b in Q]); Y, sd, z = tidy(X, SD, mo); np.savez(f'{DATA}/tongue_free_{which}.npz', raw=X, raw_sd=SD, P=Y, sd=sd, z=z, motion=mo); print(which, go, N, 'frames', flush=True)
    if sys.argv[1] == 'join':
        for which in sys.argv[2:]: Z = dict(np.load(f'{DATA}/tongue_free_{which}.npz')); Z['P'], Z['sd'], Z['z'] = tidy(Z['raw'], Z['raw_sd'], Z['motion']); np.savez(f'{DATA}/tongue_free_{which}.npz', **Z)
    if sys.argv[1] == 'test':
        from multiprocessing import get_context; import film.outline as O; M = marks(); ks = sorted({k for k, _, q in M}); 
        with get_context('spawn').Pool(4) as p: T = {}; [T.update(d) for d in p.map(frame_trace, [(ks[i::8], 'held') for i in range(8)])]
        import pickle; pickle.dump(T, open('/tmp/free_test.pkl', 'wb'))
        for kind in ('free', 'fast', 'rear'):
            a = np.concatenate([error(O.TP0[k][:O.NT0[k]], m) for k, m, q in M if q == kind]) / 2.8; b = np.concatenate([error(T[k][0], m) for k, m, q in M if q == kind]) / 2.8; print(kind, len(b), 'points; present trace', np.percentile(a, [50, 90]).round(2), 'free contour, held out', np.percentile(b, [50, 90]).round(2))
        for nm, c in (('hidden middle, x 205 to 245', lambda p: (p[:, 0] > 205) & (p[:, 0] < 245)), ('blade, 245 to 290', lambda p: (p[:, 0] >= 245) & (p[:, 0] < 290) & (p[:, 1] < 70)), ('front face, from 290 to the tip', lambda p: (p[:, 0] >= 290) & (np.arange(len(p)) <= apex(p))), ('tip itself', lambda p: np.arange(len(p)) == apex(p)), ('underside', lambda p: np.arange(len(p)) > apex(p))):
            a = np.concatenate([error(O.TP0[k][:O.NT0[k]], m)[c(m)] for k, m, q in M if q == 'free']) / 2.8; b = np.concatenate([error(T[k][0], m)[c(m)] for k, m, q in M if q == 'free']) / 2.8; print('  ', nm, len(b), np.percentile(a, [50, 90]).round(2), np.percentile(b, [50, 90]).round(2))
