"""A fast stand-in for the deformable tongue at rest: a network from activations, jaw, and hyoid to the nodes of the surface, learned from solved shapes.
tongue_net.py sample OUT.npz SEED N | train. Writes results/tongue_net.npz"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.fit_hydrostat import *; import glob
def solve_from(m, t=Tissue()):
    """Shape for activations a with the jaw and hyoid at xf, starting from the solved shape x0 of activations a0 in the same place."""
    ref = tuple(map(jnp.array, reference(m.X, m.quad))); fix = jnp.concatenate([m.jaw, m.hyo])
    def f(x0, a0, a, xf0, xf):
        def go(x, u): return equilibrium(m, ref, a0 + (a - a0) * u, t, x, xf0 + (xf - xf0) * u, fix, palate, 7)[0], None
        x = jax.lax.scan(go, x0, jnp.arange(1, 5) / 4)[0]; x, K, g = equilibrium(m, ref, a, t, x, xf, fix, palate, 6); return x, g
    return jax.jit(jax.vmap(f))
def starts():
    """Solved shapes of the film: frame, nodes, activations."""
    R = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(f'{DATA}/fe/[ts]?.npz'))]; return tuple(np.concatenate([r[n] for r in R]) for n in ('k', 'x', 'a'))
def nodes(m): return np.r_[np.array(m.top), np.array(m.under)[1:]]
if __name__ == '__main__':
    m = make()
    if sys.argv[1] == 'sample':
        rng = np.random.default_rng(int(sys.argv[3])); n = int(sys.argv[4]); K, X, A = starts(); f = solve_from(m); B = 16; I, O_ = [], []; import time; t0 = time.time()
        while len(I) * B < n and time.time() - t0 < 200:
            i, j = rng.integers(0, len(K), (2, B)); w = rng.random((B, 1)) * rng.choice([0, 1], (B, 1)); a = np.clip((1 - w) * A[i] + w * A[j], 0, 1); a = np.clip(a * np.exp(rng.normal(0, .5, a.shape)) + rng.choice([0, 1], a.shape, p=[.75, .25]) * rng.exponential(.12, a.shape), 0, 1); a[rng.random(a.shape) < .1] = 0; xf0 = np.stack([fixed(m, int(K[q])) for q in i]); xf = np.stack([fixed(m, int(K[q])) for q in np.where(rng.random(B) < .5, i, j)]); x, g = f(jnp.array(X[i]), jnp.array(A[i]), jnp.array(a), jnp.array(xf0), jnp.array(xf)); ok = np.array(g) < .02; I.append(np.c_[a, xf[:, [0, 1, 3]].reshape(B, -1), ok]); O_.append(np.array(x)[:, nodes(m)])
        I = np.concatenate(I); O_ = np.concatenate(O_); ok = I[:, -1] > 0; print(len(I), 'solved', ok.mean().round(3), round(time.time() - t0)); np.savez(sys.argv[2], i=I[ok, :-1], o=O_[ok])
    if sys.argv[1] == 'train':
        R = [np.load(f) for f in sorted(glob.glob(f'{DATA}/fe/net?.npz'))]; I = np.concatenate([r['i'] for r in R]); Y = np.concatenate([r['o'] for r in R]).reshape(len(I), -1); K, X, A = starts(); I = np.r_[I, np.c_[A, np.stack([fixed(m, int(k)) for k in K])[:, [0, 1, 3]].reshape(len(K), -1)]]; Y = np.r_[Y, X[:, nodes(m)].reshape(len(K), -1)]; p = np.random.default_rng(0).permutation(len(I)); I, Y = I[p], Y[p]; te = np.arange(len(I)) % 10 == 0; mu, sd = I[~te].mean(0), I[~te].std(0) + 1e-3; m0 = Y[~te].mean(0); U, S, V = np.linalg.svd(Y[~te] - m0, full_matrices=False); V = V[:14]; print('shape components: error left, mm', (10 * np.sqrt(((Y[te] - m0 - (Y[te] - m0) @ V.T @ V) ** 2).mean())).round(3)); Zt = (Y - m0) @ V.T; zs = Zt[~te].std(0)
        s = I[~te].std(0) + .05; f0 = lambda x: (x - mu) / s; k = jax.random.PRNGKey(0); L = []; d = [I.shape[1], 128, 128, 14]
        for a, b in zip(d[:-1], d[1:]): k, q = jax.random.split(k); L.append((jax.random.normal(q, (a, b)) / np.sqrt(a), jnp.zeros(b)))
        def net(L, x):
            h = f0(x)
            for W, b in L[:-1]: h = jnp.tanh(h @ W + b)
            return h @ L[-1][0] + L[-1][1]
        w = jnp.array(S[:14] / S[0]) ** .5; T = jnp.array(Zt / zs); loss = lambda L, i: jnp.mean(((net(L, J[i]) - T[i]) * w) ** 2) + 1e-6 * sum((W ** 2).sum() for W, _ in L); J = jnp.array(I); tr = jnp.array(np.where(~te)[0]); G = jax.grad(loss); n = 9000
        def step(c, i): L, a, b = c; g = G(L, tr[jax.random.randint(jax.random.PRNGKey(i), (256,), 0, len(tr))]); a = jax.tree.map(lambda u, v: .9 * u + .1 * v, a, g); b = jax.tree.map(lambda u, v: .999 * u + .001 * v * v, b, g); lr = 3e-3 * .5 * (1 + jnp.cos(jnp.pi * i / n)) + 1e-5; return (jax.tree.map(lambda q, u, v: q - lr * u / (1 - .9 ** (i + 1.)) / (jnp.sqrt(v / (1 - .999 ** (i + 1.))) + 1e-8), L, a, b), a, b), None
        z = jax.tree.map(jnp.zeros_like, L); (L, _, _), _ = jax.jit(lambda c: jax.lax.scan(step, c, jnp.arange(n)))((L, z, z)); P = np.array(net(L, J)) * zs @ V + m0; e = 10 * np.hypot(*(P - Y).reshape(len(I), -1, 2)[te].transpose(2, 0, 1)); print(len(I), 'shapes; error of the network on shapes kept out, mm, median and 90%', np.percentile(e, [50, 90]).round(2)); film = np.where(p >= len(p) - len(K))[0]; e = 10 * np.hypot(*(P - Y).reshape(len(I), -1, 2)[np.intersect1d(film, np.where(te)[0])].transpose(2, 0, 1)); print('on shapes of the film kept out', np.percentile(e, [50, 90]).round(2))
        np.savez('results/tongue_net.npz', mu=mu, s=s, V=V, m0=m0, zs=zs, **{f'W{i}': a for i, (a, _) in enumerate(L)}, **{f'b{i}': b for i, (_, b) in enumerate(L)})
