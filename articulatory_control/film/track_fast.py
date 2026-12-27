"""Front and top of the tongue traced again on single frames, so that quick movements are kept.

Four things flattened them in film/track_tongue.py: the jaw pose used to subtract the teeth was smoothed over 5 to 9 frames, neighboring frames
were combined, each frame's contour was pulled toward the median of five frames, and one smoothing constant was used for the whole film.
Here the teeth are subtracted with the pose of the same frame (film/jaw_exact.py), the surface is scored in that single frame, and several
whole contours are kept per frame. The path through them may jump when the picture changes.

The score of a surface point is learned from marked points (film/marks/tongue_fast.json), in four parts by
event, and each part is scored with weights learned without it. track_fast.py learn | score | trace"""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from scipy.ndimage import map_coordinates, uniform_filter1d, maximum_filter1d
from film.track_tongue import CEN, ANG, A, S0, radius_of, PALATE; from film.layers import BOX
RAD = np.arange(24., 132., 1.); HERE = pathlib.Path(__file__).parent; NR = len(RAD)
def beads():
    """Bright and dark dots fixed to the film (film/track_lip_outline.py), a row in film coordinates."""
    return np.array([(403.1 - 17.25 * k, 121 - 13.45 * k) for k in range(-1, 14)])
def polar(img, sig):
    q = np.arange(RAD[0] - 14, RAD[-1] + 15); im = cv2.GaussianBlur(np.array(img), (0, 0), sig); X, Y = CEN[0] + q[None] * np.cos(A)[:, None] - BOX[0], CEN[1] - q[None] * np.sin(A)[:, None] - BOX[1]; return map_coordinates(im, [Y, X], order=1, mode='nearest')
def shift_mean(P, a, b): c = np.cumsum(np.pad(P, ((0, 0), (1, 0))), 1); i = np.arange(14, 14 + NR); return (c[:, i + b] - c[:, i + a]) / (b - a)
def feats(img, sig=.9):
    """Features of every position on every ray (rays, positions, features): brightness steps and bright lines at three widths, the darkness outside, and whether a step as strong lies farther out or in."""
    P = polar(img, sig); m = lambda a, b: shift_mean(P, a, b); out = []; steps = []
    for n in (3, 5, 9): d = m(-n, 0) - m(1, n + 1); steps.append(d); out += [np.tanh(d / .03), np.tanh(d / .10)]
    for n in (2, 3): r = m(-n, 1) - .5 * (m(-n - 5, -n - 1) + m(2, 6)); out += [np.tanh(r / .03), np.tanh(r / .10)]
    s = np.tanh(np.maximum(steps[1], 0) / .05); w = 22; far = np.stack([np.pad(s, ((0, 0), (0, w + 4)))[:, 4 + j:4 + j + NR] for j in range(w)]).max(0); near = np.stack([np.pad(s, ((0, 0), (w + 4, 0)))[:, w - 1 - j:w - 1 - j + NR] for j in range(w)]).max(0)
    out += [np.clip(m(-6, 0) / .1, -2, 3), np.clip(m(1, 8) / .1, -2, 3), np.clip(m(1, 14) / .1, -2, 3), far, near, far * s, near * s]; return np.stack(out, -1)
LIM = np.minimum(radius_of(PALATE), 400.)
def geom():
    g = RAD[None] - np.minimum(LIM, 131)[:, None]; r = np.broadcast_to(RAD[None], (len(ANG), NR)); return np.stack([np.clip(g - 1, 0, 25) / 10, (np.clip(g - 1, 0, 25) / 10) ** 2, (r - 75) / 30, ((r - 75) / 30) ** 2, np.exp(-(g + 3) ** 2 / 18)], -1)
def design(R1, R2, k):
    """Features of the single frame, of the combined frame (steps and lines only), of the distance to the palate, and the angle."""
    f = np.concatenate([feats(R1[k]), feats(R2[k])[..., :10], geom()], -1); g = np.stack([np.clip((ANG - 60) / 40, -1.5, 1.5), np.maximum(ANG - 100, 0) / 40], -1); return np.concatenate([f, np.broadcast_to(g[:, None], f.shape[:2] + (2,))], -1).astype('f4')
def marks():
    J = json.load(open(HERE / 'marks/tongue_fast.json'))['frames']; out = {}
    for f, m in J.items():
        t = np.full(len(ANG), np.nan)
        for s in ('front', 'rear'):
            if len(m[s]) < 2: continue
            d = np.array(m[s]) - CEN; a = np.degrees(np.arctan2(-d[:, 1], d[:, 0])); r = np.hypot(*d.T); o = np.argsort(a); k = (ANG >= a.min() - 1) & (ANG <= a.max() + 1); t[k] = np.interp(ANG[k], a[o], r[o])
        out[int(f) - S0] = (t, m['set'], m['event'])
    return out
def old_marks():
    """Points of earlier marked frames that fall on these rays (film/marks/tract.json: dorsum; rear_tongue.json: above the root)."""
    out = {}
    for n in ('tract', 'rear_tongue'):
        for f, m in json.load(open(HERE / f'marks/{n}.json')).items():
            if f == 'note' or not m.get('tongue'): continue
            P = np.array(m['tongue'], float); d = P - CEN; a = np.degrees(np.arctan2(-d[:, 1], d[:, 0])) % 360; r = np.hypot(*d.T); o = np.argsort(a); k = (ANG % 360 >= a.min()) & (ANG % 360 <= min(a.max(), 200)); t = np.full(len(ANG), np.nan); t[k] = np.interp(ANG[k] % 360, a[o], r[o]); out.setdefault(int(f) - S0, t)
    return out
NF = 4          # folds by event
def soft(T): q = np.exp(-.5 * ((RAD[None] - T[:, None]) / 1.5) ** 2); return q / q.sum(1, keepdims=True)
def net(p, x): return np.tanh(x @ p['a'] + p['b']) @ p['c'] + x @ p['d']
def train(X, T, h=32, lam=3e-3, steps=600, seed=0):
    """Score of a position on a ray: a network with one hidden layer, trained as a choice among all positions of the ray, target 1.5 px wide."""
    import jax, jax.numpy as jnp; X, q = jnp.array(X), jnp.array(soft(T)); k = jax.random.split(jax.random.PRNGKey(seed), 2); n = X.shape[-1]; p = dict(a=jax.random.normal(k[0], (n, h)) * .15, b=jnp.zeros(h), c=jax.random.normal(k[1], (h,)) * .1, d=jnp.zeros(n)); f = lambda p, x: jnp.tanh(x @ p['a'] + p['b']) @ p['c'] + x @ p['d']
    loss = lambda p: -(q * jax.nn.log_softmax(f(p, X), 1)).sum(1).mean() + lam * ((p['a'] ** 2).sum() * .3 + (p['c'] ** 2).sum() * .3 + (p['d'] ** 2).sum() * 3); m = v = jax.tree.map(jnp.zeros_like, p)
    def st(c, i): p, m, v = c; g = jax.grad(loss)(p); m = jax.tree.map(lambda a, b: .9 * a + .1 * b, m, g); v = jax.tree.map(lambda a, b: .999 * a + .001 * b * b, v, g); lr = .01 * jnp.cos(i / steps * 1.5); return (jax.tree.map(lambda p, m, v: p - lr * (m / (1 - .9 ** (i + 1))) / (jnp.sqrt(v / (1 - .999 ** (i + 1))) + 1e-8), p, m, v), m, v), None
    return {a: np.array(b) for a, b in jax.jit(lambda c: jax.lax.scan(st, c, jnp.arange(steps)))((p, m, v))[0][0].items()}
def learn_one(f):
    """Weights without the marked frames of fold f (f = NF: all but the final set, which is never used here)."""
    R1, R2 = [np.load(f'{DATA}/{n}.npy', mmap_mode='r') for n in ('single', 'remainder')]; M = marks(); O = old_marks(); out = [k for k, m in M.items() if m[1] == 'final' or (f < NF and m[2] % NF == f)]; use = [(k, M[k][0]) for k in M if k not in out] + [(k, t) for k, t in O.items() if min(abs(k - j) for j in out) > 3]
    X = np.concatenate([design(R1, R2, k)[np.isfinite(t)] for k, t in use]); T = np.concatenate([t[np.isfinite(t)] for k, t in use]); mu, sd = X.mean((0, 1)), X.std((0, 1)) + 1e-3; return dict(train((X - mu) / sd, T), mu=mu, sd=sd)
def score_block(a):
    k0, k1 = a; cv2.setNumThreads(1); R1, R2 = [np.load(f'{DATA}/{n}.npy', mmap_mode='r') for n in ('single', 'remainder')]; W = dict(np.load(f'{DATA}/fast_w.npz')); W = [{a[2:]: b for a, b in W.items() if a.startswith(f'{i}_')} for i in range(NF + 1)]; fo = folds(len(R1)); o = []
    for k in range(k0, k1): D = design(R1, R2, k); o.append([net(W[f], (D - W[f]['mu']) / W[f]['sd']) for f in (NF, fo[k])])
    return np.array(o, 'f4')
def score(pool, N): b = np.linspace(0, N, 41).astype(int); Q = np.concatenate(pool.map(score_block, list(zip(b[:-1], b[1:])), chunksize=1)); np.savez(f'{DATA}/fast_score.npz', all=Q[:, 0], held=Q[:, 1])
def folds(N):
    """For every frame the fold whose weights never saw the nearest marked event (within 8 frames), or all."""
    M = {k: m for k, m in marks().items() if m[1] != 'final'}; f = np.array(sorted(M)); d = np.abs(np.arange(N)[:, None] - f); return np.where(d.min(1) > 8, NF, np.array([M[k][2] % NF for k in f])[d.argmin(1)])
def dps(L, pen, cap):
    """Best contour for a batch of frames: L (frames, rays, positions), truncated quadratic penalty on jumps between rays."""
    n, a, r = L.shape; j = np.arange(r); T = np.minimum(pen * (j[:, None] - j[None]) ** 2, cap).astype('f4'); D = -L[:, 0]; B = np.zeros((n, a, r), 'i2')
    for i in range(1, a): q = D[:, None] + T[None]; B[:, i] = q.argmin(2); D = -L[:, i] + np.take_along_axis(q, B[:, i, :, None].astype(int), 2)[..., 0]
    p = np.zeros((n, a), int); p[:, -1] = D.argmin(1)
    for i in range(a - 1, 0, -1): p[:, i - 1] = B[np.arange(n), i, p[:, i]]
    return p, D.min(1)
PAR = dict(pen=.06, cap=5., tw=.02, tc=1.2, it=5)
def path_block(a):
    L, pen, cap, tw, tc, it, lo, hi = a; L = L - L.max(2, keepdims=True); L = np.maximum(L, -9.); p, _ = dps(L, pen, cap); g = np.arange(NR)
    for _ in range(it):
        E = L.copy()
        for d in (-1, 1): q = np.roll(p, -d, 0); q[0 if d < 0 else -1] = p[0 if d < 0 else -1]; E -= np.minimum(tw * (g - q[..., None]) ** 2, tc)
        p, _ = dps(E, pen, cap)
    return p[lo:hi]
def path(pool, L, **kw):
    P = dict(PAR, **kw); N = len(L); b = np.linspace(0, N, 41).astype(int); J = [(L[max(x - 8, 0):y + 8], P['pen'], P['cap'], P['tw'], P['tc'], P['it'], x - max(x - 8, 0), y - max(x - 8, 0)) for x, y in zip(b[:-1], b[1:])]; return np.concatenate(pool.map(path_block, J, chunksize=1))
def basis(n=26, width=14., amp=5.):
    """Mean contour and shape modes: the shapes of the earlier trace over the film, plus smooth local changes of 2.5 px so that the tip and blade can move alone. Coefficients have unit variance."""
    r = np.load(f'{DATA}/tongue.npz')['r'][60:]; mu = r.mean(0); C = np.cov(r.T) * 1.5 + amp ** 2 * np.exp(-.5 * ((ANG[:, None] - ANG[None]) / width) ** 2); l, V = np.linalg.eigh(C); o = np.argsort(l)[::-1][:n]; return mu, V[:, o] * np.sqrt(l[o])
def measure(LP, r, s, nu=3.):
    """Given the scores as probabilities (frames, rays, positions) and the current contour r with spread s, the surface point each ray points to and its variance."""
    d = RAD - r[..., None]; q = LP * (1 + (d / s[..., None]) ** 2 / nu) ** (-(nu + 1) / 2); q /= q.sum(-1, keepdims=True); m = (q * RAD).sum(-1); return m, (q * (RAD - m[..., None]) ** 2).sum(-1)
def strength(R, r, near=2):
    """How clear the edge is at contour r (frames, rays), 0 to 1: the largest step from tissue to air within 2 px, in the single frame."""
    out = np.zeros(r.shape, 'f4'); i = np.arange(len(ANG))
    for k in range(len(r)): P = polar(R[k], 1.2); d = shift_mean(P, -5, 0) - shift_mean(P, 1, 6); j = np.clip(np.round(r[k] - RAD[0]).astype(int), 0, NR - 1); out[k] = np.tanh(np.maximum(np.max([d[i, np.clip(j + q, 0, NR - 1)] for q in range(-near, near + 1)], 0), 0) / .05)
    return out
def strength_block(a): return strength(np.load(f'{DATA}/single.npy', mmap_mode='r')[a[0]:a[1]], a[2])
def strong(pool, r): b = np.linspace(0, len(r), 41).astype(int); return np.concatenate(pool.map(strength_block, [(x, y, r[x:y]) for x, y in zip(b[:-1], b[1:])], chunksize=1))
def motion(R):
    """How much the picture of the tongue changes from one frame to the next, above the film grain (0: none)."""
    x0, x1, y0, y1 = 180 - BOX[0], 315 - BOX[0], 15, 110; F = np.array([cv2.GaussianBlur(np.array(R[k][y0 - 5:y1 + 5, x0 - 5:x1 + 5]), (0, 0), 2.) for k in range(len(R))]); d = np.r_[0, np.sqrt(np.mean(np.diff(F, axis=0) ** 2, (1, 2)))]; return np.maximum(d / np.percentile(d[60:], 25) - 1, 0)
def solve(Y, V, mu, B):
    """Each frame alone: posterior of the shape coefficients."""
    n = B.shape[1]; P = np.linalg.inv(np.eye(n) + np.einsum('ai,ka,aj->kij', B, 1 / V, B)); z = np.einsum('kij,kj->ki', P, np.einsum('ai,ka->ki', B, (Y - mu) / V)); return z, P
def smooth(z, P, q):
    """Random walk of the coefficients with step variance q (frames,), forward and back. z, P: what each frame alone says, with the unit prior taken out once."""
    n = z.shape[1]; I = np.eye(n); L = np.linalg.inv(P) - I; h = np.einsum('kij,kj->ki', L + I, z); f, Pf, g, Pg = [], [], [], []; m, C = np.zeros(n), I
    for k in range(len(z)):
        if k: C = C * (1 - np.minimum(q[k], 1)) + np.minimum(q[k], 1) * I if False else C + q[k] * I; C = np.linalg.inv(np.linalg.inv(C) + 1e-3 * I)
        g.append(m); Pg.append(C); Ci = np.linalg.inv(C); C2 = np.linalg.inv(Ci + L[k]); m = C2 @ (Ci @ m + h[k]); C = C2; f.append(m); Pf.append(C)
    out, Po = [f[-1]], [Pf[-1]]
    for k in range(len(z) - 2, -1, -1): K = Pf[k] @ np.linalg.inv(Pg[k + 1]); out.append(f[k] + K @ (out[-1] - g[k + 1])); Po.append(Pf[k] + K @ (Po[-1] - Pg[k + 1]) @ K.T)
    return np.array(out[::-1]), np.array(Po[::-1])
OPT = dict(q0=.05, q1=10., infl=1., s=(10., 6., 4., 3.), floor=1., faint=8.)
def contour(L, p0, mo, mu, B, pool=None, **kw):
    """Whole-film trace from scores L: contour, its standard deviation, and what the single frames say."""
    O = dict(OPT, **kw); LP = np.exp(L - L.max(2, keepdims=True)); LP = LP / LP.sum(2, keepdims=True) + 2e-4; r = RAD[p0].astype(float); q = O['q0'] + O['q1'] * mo ** 2
    for i, s in enumerate(O['s']):
        Y, V = measure(LP, r, np.full_like(r, s)); V = O['infl'] * (V + O['floor'] ** 2 + (O['faint'] * (1 - strong(pool, Y))) ** 2); z, P = solve(Y, V, mu, B)
        if i >= 1: z, P = smooth(z, P, q)
        r = mu + z @ B.T
    return r, np.sqrt(np.einsum('ai,kij,aj->ka', B, P, B)), Y, V
EA = [int(np.argmin(abs(ANG - v))) for v in (16, 20, 24, 28, 32, 36, 44, 52, 64, 80)]
def end_angle(r, e, lam=10.):
    """Angle at which the visible front of the tongue ends, from the contour and the edge strength near the tip (ridge regression on the marked frames; the final set is not used)."""
    J = json.load(open(HERE / 'marks/tongue_fast.json'))['frames']; q = {int(f) - S0: np.array(m['front'][-1]) for f, m in J.items() if m['set'] != 'final'}; K = np.array(list(q)); Q = np.array(list(q.values())); y = np.degrees(np.arctan2(CEN[1] - Q[:, 1], Q[:, 0] - CEN[0])); X = np.c_[r[:, EA] / 10, e[:, EA[:6]] * 2]; m = X[K].mean(0); D = X[K] - m; w = np.linalg.solve(D.T @ D + lam * np.eye(D.shape[1]), D.T @ (y - y.mean()))
    a = np.clip(y.mean() + (X - m) @ w, 16, 40); return np.convolve(np.pad(a, 1, mode='edge'), [.25, .5, .25], 'valid')
def rear_rays():
    """Radius of the rear trace (film/track_rear.py) on these rays. Beside the soft palate two edges can be equally clear, and the choice made there is kept; only the position near that edge follows the single frame."""
    Q = np.load(f'{DATA}/rear.npz')['L']; out = []; a = np.radians(ANG)
    for L in Q: d = L - CEN; an = np.unwrap(np.arctan2(-d[:, 1], d[:, 0]) % (2 * np.pi)); o = np.argsort(an); out.append(np.interp(a, an[o], np.hypot(*d.T)[o]))
    return np.array(out)
def trace(pool, which='all', **kw):
    L = np.load(f'{DATA}/fast_score.npz')[which]; rear = rear_rays(); g = np.clip((ANG - 118) / 20, 0, 1)[None, :, None]; L = L - g * np.minimum(.5 * ((RAD - rear[..., None]) / 5.) ** 2, 8.); mo = motion(np.load(f'{DATA}/single.npy', mmap_mode='r')); mu, B = basis(); r, sd, Y, V = contour(L, path(pool, L, pen=.015, cap=3., tw=.01, tc=.5), mo, mu, B, pool, **kw); e = strong(pool, r); return dict(r=r, sd=sd, e=e, end=end_angle(r, e), motion=mo)
if __name__ == '__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(4) as pool:
        if sys.argv[1] == 'learn': W = pool.map(learn_one, range(NF + 1), chunksize=1); np.savez(f'{DATA}/fast_w.npz', **{f'{i}_{a}': b for i, w in enumerate(W) for a, b in w.items()})
        elif sys.argv[1] == 'trace': [np.savez(f'{DATA}/tongue_{n}.npz', **trace(pool, w)) for n, w in (('fast', 'all'), ('fast_held', 'held'))]
        elif sys.argv[1] == 'score': score(pool, len(np.load(f'{DATA}/single.npy', mmap_mode='r')))
