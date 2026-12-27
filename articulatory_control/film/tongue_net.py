"""A fast stand-in for the deformable tongue at rest: a network from activations, jaw, and hyoid to the nodes of the surface, learned from solved shapes.
tongue_net.py sample OUT.npz SEED N | press OUT.npz SEED N | train. Writes results/tongue_net.npz"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.fit_hydrostat import *; import glob
def solve_from(m, t=Tissue(), palate=palate):
    """Shape for activations a with the jaw and hyoid at xf, starting from the solved shape x0 of activations a0 in the same place."""
    ref = tuple(map(jnp.array, reference(m.X, m.quad))); fix = jnp.concatenate([m.jaw, m.hyo])
    def f(x0, a0, a, xf0, xf):
        def go(x, u): return equilibrium(m, ref, a0 + (a - a0) * u, t, x, xf0 + (xf - xf0) * u, fix, palate, 7)[0], None
        x = jax.lax.scan(go, x0, jnp.arange(1, 5) / 4)[0]; x, K, g = equilibrium(m, ref, a, t, x, xf, fix, palate, 6); return x, g
    return jax.jit(jax.vmap(f))
def starts():
    """Solved shapes of the film: frame, nodes, activations."""
    R = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(f'{DATA}/fe/[ts]?.npz'))]; return tuple(np.concatenate([r[n] for r in R]) for n in ('k', 'x', 'a'))
_v = np.stack([OL.VS['ux'], np.median(OL.UND[70:1664], 0)], 1); _v = cm(_v[np.argsort(_v[:, 0])]); _h = cm(OL.HARD); _r = np.vstack([_v[_v[:, 0] < _h[0, 0] - .02], _h]); RX, RY = _r[(_r[:, 0] > -2.9)].T          # raised soft palate and hard palate as one roof
def roof(p): return jnp.where((p[:, 0] > RX[0]) & (p[:, 0] < RX[-1]), jax.nn.relu(p[:, 1] - jnp.interp(p[:, 0], jnp.array(RX), jnp.array(RY))), 0.)
XSPLIT = 1.6          # cm; contact in front of it belongs to the blade and tip, behind it to the body
def pressure(P):
    """Force of the palate on the surface nodes P (n, 2), kPa cm (0.1 N per cm of width): blade with tip, and body. 400 is the stiffness of the contact in vt/hydrostat.py."""
    f = 400. * roof(P); w = jax.nn.sigmoid((P[:, 0] - XSPLIT) / .1); return jnp.stack([(f * w).sum(), (f * (1 - w)).sum()])
def jaw_step():
    """Change of the fixed nodes (jaw0, jaw1, hyoid0) per cm of jaw opening, from the film."""
    from film.fit_controller import FT, FX; m = make(); t = (np.arange(len(LINE)) + 48) / 30.005; ja = np.interp(t, FT['t'], FX[:, 0]); k = np.arange(100, 1600, 3); Y = np.stack([fixed(m, int(q)).ravel() for q in k]); H = HY[k]; A = np.c_[np.ones(len(k)), ja[k], H]; return np.linalg.lstsq(A, Y, rcond=None)[0][1].reshape(-1, 2)
def nodes(m): return np.r_[np.array(m.top), np.array(m.under)[1:]]
if __name__ == '__main__':
    m = make()
    if sys.argv[1] == 'sample':
        rng = np.random.default_rng(int(sys.argv[3])); n = int(sys.argv[4]); K, X, A = starts(); f = solve_from(m); B = 16; I, O_ = [], []; import time; t0 = time.time()
        while len(I) * B < n and time.time() - t0 < 200:
            i, j = rng.integers(0, len(K), (2, B)); w = rng.random((B, 1)) * rng.choice([0, 1], (B, 1)); a = np.clip((1 - w) * A[i] + w * A[j], 0, 1); a = np.clip(a * np.exp(rng.normal(0, .5, a.shape)) + rng.choice([0, 1], a.shape, p=[.75, .25]) * rng.exponential(.12, a.shape), 0, 1); a[rng.random(a.shape) < .1] = 0; xf0 = np.stack([fixed(m, int(K[q])) for q in i]); xf = np.stack([fixed(m, int(K[q])) for q in np.where(rng.random(B) < .5, i, j)]); x, g = f(jnp.array(X[i]), jnp.array(A[i]), jnp.array(a), jnp.array(xf0), jnp.array(xf)); ok = np.array(g) < .02; I.append(np.c_[a, xf[:, [0, 1, 3]].reshape(B, -1), ok]); O_.append(np.array(x)[:, nodes(m)])
        I = np.concatenate(I); O_ = np.concatenate(O_); ok = I[:, -1] > 0; print(len(I), 'solved', ok.mean().round(3), round(time.time() - t0)); np.savez(sys.argv[2], i=I[ok, :-1], o=O_[ok])
    if sys.argv[1] == 'press':          # around the closures, with stronger commands, other jaw positions, and the soft palate as part of the roof
        rng = np.random.default_rng(100 + int(sys.argv[3])); n = int(sys.argv[4]); K, X, A = starts(); f = solve_from(m, palate=roof); B = 16; I, O_ = [], []; import time; t0 = time.time(); dj = jaw_step(); top = np.array(m.top); hi = np.array([np.max(np.where((x[top, 0] > RX[0]) & (x[top, 0] < RX[-1]), x[top, 1] - np.interp(x[top, 0], RX, RY), -9)) for x in X]); near = np.where(hi > -.25)[0]; print('shapes near the roof', len(near))
        while len(I) * B < n and time.time() - t0 < 270:
            i = rng.choice(near, B); j = rng.integers(0, len(K), B); w = rng.random((B, 1)) * rng.choice([0, 1], (B, 1)); a = np.clip(((1 - w) * A[i] + w * A[j]) * np.exp(rng.normal(.45, .55, (B, 12))) + rng.choice([0, 1], (B, 12), p=[.8, .2]) * rng.exponential(.12, (B, 12)), 0, 1); a[rng.random(a.shape) < .08] = 0; xf0 = np.stack([fixed(m, int(K[q])) for q in i]); xf = xf0 + rng.normal(0, .3, (B, 1, 1)) * rng.choice([0, 1], (B, 1, 1)) * dj; x, g = f(jnp.array(X[i]), jnp.array(A[i]), jnp.array(a), jnp.array(xf0), jnp.array(xf)); ok = np.array(g) < .03; I.append(np.c_[a, xf[:, [0, 1, 3]].reshape(B, -1), ok]); O_.append(np.array(x)[:, nodes(m)])
        I = np.concatenate(I); O_ = np.concatenate(O_); ok = I[:, -1] > 0; P = np.array(jax.vmap(lambda v: pressure(v[:len(top)]))(jnp.array(O_))); print(len(I), 'solved', ok.mean().round(3), 'in contact', (P.max(1) > .2).mean().round(2), 'force', np.percentile(P[P > .2], [10, 50, 90]).round(1), round(time.time() - t0)); np.savez(sys.argv[2], i=I[ok, :-1], o=O_[ok])
    if sys.argv[1] == 'train':
        m = make(); nt = len(m.top); R = [np.load(f) for g in ('net', 'press') for f in sorted(glob.glob(f'{DATA}/fe/{g}?.npz'))]; I = np.concatenate([r['i'] for r in R]); Y = np.concatenate([r['o'] for r in R]).reshape(len(I), -1); K, X, A = starts(); I = np.r_[I, np.c_[A, np.stack([fixed(m, int(k)) for k in K])[:, [0, 1, 3]].reshape(len(K), -1)]]; Y = np.r_[Y, X[:, nodes(m)].reshape(len(K), -1)]; film = np.arange(len(I)) >= len(I) - len(K)
        pen = np.array(jax.vmap(lambda v: roof(v[:nt]).max())(jnp.array(Y.reshape(len(I), -1, 2)))); ok = film | (pen < .06); print('shapes', len(I), 'dropped because they pass the soft palate', int((~ok).sum())); F_ = np.array(jax.vmap(lambda v: pressure(v[:nt]))(jnp.array(Y.reshape(len(I), -1, 2)))); I, Y, F_, film = I[ok], Y[ok], F_[ok], film[ok]; p = np.random.default_rng(0).permutation(len(I)); I, Y, F_, film = I[p], Y[p], np.log1p(F_[p]), film[p]; te = np.arange(len(I)) % 10 == 0
        mu, m0 = I[~te].mean(0), Y[~te].mean(0); U, S, V = np.linalg.svd(Y[~te] - m0, full_matrices=False); V = V[:14]; Zt = (Y - m0) @ V.T; zs = Zt[~te].std(0); s = I[~te].std(0) + .05; J = jnp.array(I); tr = jnp.array(np.where(~te)[0]); print('shape components: error left, mm', (10 * np.sqrt(((Y[te] - m0 - (Y[te] - m0) @ V.T @ V) ** 2).mean())).round(3))
        def net(L, x):
            h = (x - mu) / s
            for W, b in L[:-1]: h = jnp.tanh(h @ W + b)
            return h @ L[-1][0] + L[-1][1]
        def fit(T, w, d, n, seed):
            k = jax.random.PRNGKey(seed); L = []; T = jnp.array(T)
            for a, b in zip(d[:-1], d[1:]): k, q = jax.random.split(k); L.append((jax.random.normal(q, (a, b)) / np.sqrt(a), jnp.zeros(b)))
            G = jax.grad(lambda L, i: jnp.mean(((net(L, J[i]) - T[i]) * w) ** 2) + 1e-6 * sum((W ** 2).sum() for W, _ in L))
            def step(c, i): L, a, b = c; g = G(L, tr[jax.random.randint(jax.random.PRNGKey(i), (256,), 0, len(tr))]); a = jax.tree.map(lambda u, v: .9 * u + .1 * v, a, g); b = jax.tree.map(lambda u, v: .999 * u + .001 * v * v, b, g); lr = 3e-3 * .5 * (1 + jnp.cos(jnp.pi * i / n)) + 1e-5; return (jax.tree.map(lambda q, u, v: q - lr * u / (1 - .9 ** (i + 1.)) / (jnp.sqrt(v / (1 - .999 ** (i + 1.))) + 1e-8), L, a, b), a, b), None
            z = jax.tree.map(jnp.zeros_like, L); return jax.jit(lambda c: jax.lax.scan(step, c, jnp.arange(n)))((L, z, z))[0][0]
        L = fit(Zt / zs, jnp.array(S[:14] / S[0]) ** .5, [I.shape[1], 128, 128, 14], 12000, 0); P = np.array(net(L, J)) * zs @ V + m0; e = 10 * np.hypot(*(P - Y).reshape(len(I), -1, 2).transpose(2, 0, 1)); print('network, mm, median and 90%: shapes kept out', np.percentile(e[te], [50, 90]).round(2), 'film shapes kept out', np.percentile(e[te & film], [50, 90]).round(2), 'kept out in contact', np.percentile(e[te & (F_.max(1) > .3)], [50, 90]).round(2))
        LP = fit(F_, 1., [I.shape[1], 64, 64, 2], 9000, 1); f = np.maximum(np.array(net(LP, J)), 0)[te]; g = F_[te]; print('contact force, log(1 + kPa cm): error median and 90%', np.percentile(abs(f - g), [50, 90]).round(3), 'r', [round(float(np.corrcoef(f[:, i], g[:, i])[0, 1]), 3) for i in (0, 1)], 'contact found', round(float(((f > .5) == (g > .5)).mean()), 3), 'share in contact', (g > .5).mean(0).round(2))
        np.savez('results/tongue_net.npz', mu=mu, s=s, V=V, m0=m0, zs=zs, **{f'W{i}': a for i, (a, _) in enumerate(L)}, **{f'b{i}': b for i, (_, b) in enumerate(L)}, **{f'PW{i}': a for i, (a, _) in enumerate(LP)}, **{f'Pb{i}': b for i, (_, b) in enumerate(LP)})
