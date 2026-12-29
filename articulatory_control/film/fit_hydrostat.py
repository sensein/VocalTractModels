"""Muscle activations that give the deformable tongue (vt/hydrostat.py) the traced contour, frame by frame, at rest in each position.
The jaw and the hyoid move their nodes as tracked. The tongue without activation has the median contour of the pauses between the words, which is an assumption: the film
shows no tongue without muscle tone. Distances are measured from the surface nodes to the traced line, along its normal, weighted by the trace's uncertainty.
fit_hydrostat.py OUT.npz PART PARTS [every]: the middles of all sounds, or every frame of the sentences"""
import sys, os, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import jax; jax.config.update('jax_enable_x64', True)
from vt.hydrostat import *; from film.paths import DATA; import film.outline as OL; from film.jaw_exact import mat; from film.underside import SPINE; from scipy.ndimage import median_filter
O_ = np.array([223., 115.]); cm = lambda P: (np.asarray(P, float) - O_) * [1, -1] / 28.; px = lambda P: np.asarray(P) * [28, -28] + O_
from film.contour import even, whole; LINE, SE, _ = whole(); SE = SE / 28; SEL = np.arange(100, 1330); JP = np.load(f'{DATA}/jaw_exact.npz')['p']; HY = np.stack([median_filter(v, 7) for v in np.load(f'{DATA}/hyoid.npz')['xy'].T], 1); H3 = lambda k: np.vstack([mat(JP[k], None)[:2], [0, 0, 1]])
def pauses():
    """Frames between the single words, from 0.2 s after one to 0.33 s before the next."""
    from film.sentences import EV, LAG_S; f = lambda e, l, v: round((v * .001 - l) * 30.005); on = [f(e, l, e['schwa'][0]) if e.get('schwa') else f(e, l, e['t_v']) - 4 for e, l in zip(EV, LAG_S)]; off = [f(e, l, e['v_off'] if e.get('v_off') else e['t_v']) for e, l in zip(EV, LAG_S)]; k = np.concatenate([np.arange(a + 6, b - 10) for a, b in zip(off[:-1], on[1:])]) - 48; return k[(k > 70) & (k < 1660)]
PAUSE = pauses()          # rest: the median contour, jaw, and hyoid between the words. This is a pause in speaking, not a tongue without muscle tone, which the film doesn't show
JP0 = np.median(JP[PAUSE], 0); HY0 = np.median(HY[PAUSE], 0); GT = (mat(JP0, None)[:2] @ np.r_[SPINE, 1.])[:2]; HYO = np.array([186., 214.]) + HY0 - np.median(HY[SEL], 0); STY = np.array([70., 20.])          # mental spine, seen on the jaw; hyoid; styloid process (above and behind the picture's palate, a guess), px
def make(nx=20, ny=6): C = cm(np.median(LINE[PAUSE], 0)); m = build(C[:40], C[39:], cm(GT), cm(HYO), cm(STY), nx, ny); return m._replace(X=jnp.array(m.X, float), fib=jnp.array(m.fib, float), out=jnp.array(m.out, float))
def fixed(m, k):
    """Places of the nodes on the jaw and hyoid in frame k."""
    M = H3(k) @ np.linalg.inv(np.vstack([mat(JP0, None)[:2], [0, 0, 1]])); j = np.c_[px(m.X[m.jaw]), np.ones(len(m.jaw))] @ M.T; h = px(m.X[m.hyo]) + HY[k] - HY0; return np.vstack([cm(j[:, :2]), cm(h)])
PX_, PY_ = cm(OL.HARD).T
def palate(p): return jnp.where((p[:, 0] > PX_[0]) & (p[:, 0] < PX_[-1]), jax.nn.relu(p[:, 1] - jnp.interp(p[:, 0], jnp.array(PX_), jnp.array(PY_)) - .0), 0.)
def nearest(P, L):
    """Closest points of the polyline L to the points P, and the line's normals there."""
    a, b = L[:-1], L[1:]; e = b - a; t = jnp.clip(((P[:, None] - a) * e).sum(-1) / ((e * e).sum(-1) + 1e-9), 0, 1); q = a + t[..., None] * e; i = ((q - P[:, None]) ** 2).sum(-1).argmin(1); r = jnp.arange(len(P)); n = jnp.stack([-e[:, 1], e[:, 0]], -1) / (jnp.sqrt((e * e).sum(-1)) + 1e-9)[:, None]; return q[r, i], n[i], i
LAM = float(os.environ.get('LAM', 50.))          # weight of the effort (sum of squared activations) against the squared distance over its uncertainty. At 50 the distance stays near 0.5 mm, the repeatability of the trace; less weight follows the trace's own errors
def solver(m, t=Tissue(), lam=LAM, steps=14, tw=6., drop=None):
    ref = tuple(map(jnp.array, reference(m.X, m.quad))); fix = jnp.concatenate([m.jaw, m.hyo]); S = jnp.concatenate([m.top[1:], m.under[1:]]); nt = len(m.top) - 1; tip = m.top[-1]; N = len(m.X)
    def one(L, se, xf, x0, a0):
        U, D = L[:40], L[39:]; su, sd = se[:40], se[39:]
        def resid(x):
            q, n, i = nearest(x[S[:nt]], U); r1 = ((x[S[:nt]] - q) * n).sum(1) / (.06 + su[i]); q2, n2, i2 = nearest(x[S[nt:]], D); r2 = .6 * ((x[S[nt:]] - q2) * n2).sum(1) / (.06 + sd[i2]); 
            if drop: h = (i >= drop[0]) & (i < drop[1]); r1 = jnp.where(h, 0., r1); r2 = r2 * (drop[1] < 40); return jnp.concatenate([r1, r2, (0. if drop[1] >= 40 else tw) * (x[tip] - L[39]) / (.1 + se[39]), (0. if drop[0] == 0 else .5) * (x[m.top[0]] - L[0]) / (.1 + se[0])])          # a part of the contour kept out
            return jnp.concatenate([r1, r2, tw * (x[tip] - L[39]) / (.1 + se[39]), .5 * (x[m.top[0]] - L[0]) / (.1 + se[0])])
        rest = lambda a, x, n: equilibrium(m, ref, a, t, x, xf, fix, palate, n); cost = lambda x, a: (resid(x) ** 2).sum() + lam * (a ** 2).sum()
        def it(s, i):
            """One step toward the contour: four sizes of damping, of which the best is taken, or none."""
            x, a, K, c, l0 = s; R = response(m, ref, a, t, x, K, fix, palate); J = jax.jacfwd(lambda v: resid(v.reshape(-1, 2)))(x.reshape(-1)) @ R; r = resid(x); free = (a > 1e-4) | (J.T @ r + lam * a < 0); W = jnp.where(free, 1., 1e-6)
            def one(l): d = -W * jnp.linalg.solve((J * W).T @ (J * W) + (lam + l) * jnp.eye(len(a)), W * (J.T @ r + lam * a)); b = jnp.clip(a + d * jnp.minimum(1., .15 / jnp.abs(d).max()), 0., 1.); y, H, g = rest(b, x + (R @ (b - a)).reshape(-1, 2) * jnp.minimum(1., .4 / (jnp.abs(R @ (b - a)).max() + 1e-9)), 7); return y, b, H, jnp.where(jnp.isfinite(g) & (g < .05), cost(y, b), 1e12)
            L = l0 * jnp.array([.03, 1., 30., 1000.]); y, b, H, q = jax.vmap(one)(L); j = q.argmin(); ok = q[j] < c; new = (y[j], b[j], H[j], q[j], jnp.clip(L[j], 1e-3, 1e5)); return jax.tree.map(lambda u, v: jnp.where(ok, u, v), new, (x, a, K, c, jnp.clip(l0 * 100, 0, 1e6))), c
        def carry_(x, u):
            """The jaw and the hyoid move a fifth of the way; the other nodes follow as in a linear elastic body, and then come to rest."""
            K = stiffness(x, m, ref, a0, t, palate); d = jnp.zeros((N, 2)).at[fix].set((xf - m.X[fix]) / 5).reshape(-1); F2 = jnp.repeat(jnp.ones(N).at[fix].set(0.), 2); d = d - F2 * jnp.linalg.solve(K * F2[:, None] * F2[None] + jnp.diag(1 - F2) + 1e-3 * jnp.eye(2 * N), F2 * (K @ d)); y = x + d.reshape(-1, 2); return equilibrium(m, ref, a0, t, y, m.X[fix] + (xf - m.X[fix]) * u, fix, palate, 5)[0], None
        x = jax.lax.scan(carry_, x0, jnp.arange(1, 6) / 5)[0]; x, K, g = rest(a0, x, 8)
        (x, a, K, c, _), h = jax.lax.scan(it, (x, a0, K, cost(x, a0), 1.), jnp.arange(steps)); x, K, g = rest(a, x, 10); q, n, _ = nearest(x[S[:nt]], U); return x, a, jnp.abs(((x[S[:nt]] - q) * n).sum(1)) * 10, jnp.hypot(*(x[tip] - L[39])) * 10, g, h
    return jax.jit(one)
def targets():
    """Frames to fit: the middles of all sounds of the items and sentences."""
    from film.mark_sets import closures; from film.fit_controller import EV, LAG_S; F = {int(round((e['t_v'] * .001 - l) * 30.005)) - 48: e['item'] + ', vowel' for e, l in zip(EV, LAG_S)}; F.update({int(round((a + b) / 2 * 30.005)) - 48: f'{n}, {c}' for c, n, a, b in closures('tdnszkgpb')}); return dict(sorted(F.items()))
def words():
    """All frames of the two sentences, and of the item with /t/ in frame 278."""
    from film.sentences import SEG; return {k: f'sentence {i + 1}' for i, g in enumerate(SEG) for k in range(int((g[0][1] - .1) * 30.005) - 48, int((g[-1][2] + .2) * 30.005) - 48)}
if __name__ == '__main__':
    import time; m = make(); RJ = reference(m.X, m.quad)[1].min(); every = len(sys.argv) > 4; F = words() if every else targets(); K = list(F); i, n = int(sys.argv[2]), int(sys.argv[3]); K = np.array_split(K, n)[i] if every else K[i::n]; f = solver(m, steps=9 if every else 14); out = []; t0 = time.time(); a = jnp.full(len(MUS), .02)
    for k in map(int, K):
        x, a_, d, tip, g, h = f(jnp.array(cm(LINE[k])), jnp.array(SE[k]), jnp.array(fixed(m, k)), jnp.array(m.X, float), a); out.append((k, np.array(x), np.array(a_), np.array(d), float(tip), float(reference(np.array(x), m.quad)[1].min() / RJ))); print(k + 48, F[k], 'mm', np.percentile(d, [50, 90]).round(2), 'tip', round(float(tip), 2), {s: v for s, v in zip(SH, np.array(a_).round(2).tolist()) if v > .02}, 'force', '%.0e' % float(g), round(time.time() - t0), flush=True); a = .7 * a_ + .006 if every and np.median(d) < 1 else jnp.full(len(MUS), .02)
    np.savez(sys.argv[1], k=[o[0] for o in out], x=[o[1] for o in out], a=[o[2] for o in out], d=[o[3] for o in out], tip=[o[4] for o in out], minj=[o[5] for o in out], name=[F[o[0]] for o in out])
