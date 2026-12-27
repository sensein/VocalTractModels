"""This speaker's own tongue shape. The model's tongue is a disk with a straight blade, moved by four parameters, and misses the traced surface by
1.5 mm at the median and 5 mm in one tenth of the points in the sentences. Here the surface gets a correction that depends on the same
parameters (constant, linear, and quadratic terms, per gridline). It is learned on the single items, and the sentences test it. Correction
and parameters are found in turn. The number of controls stays the same."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.traced_shapes import *; from vt.geometry import shape_terms; from film.paths import DATA
SMOOTH = float(sys.argv[1]) if len(sys.argv) > 1 else 1000.
if __name__ == '__main__':
    F = np.load(f'{DATA}/features.npz'); jaw, lar = F['jaw'], F['larynx']; G = on_grid(lar); T, ok, _ = G; N = len(T); an = KNS._replace(shape=0.); n = N_PH + N_POL + N_FR
    k = np.arange(N); test = ((k >= 1364) & (k < 1484)) | ((k >= 1518) & (k < 1622)); train = (k > 60) & (k < 1310); Q = None; base = jax.jit(jax.vmap(lambda y: widths(y, an)[:n])); q, r = fit_tongue(jaw, lar, an, G); rep = lambda M: ' '.join(f'{a} {np.percentile(np.abs(M - T)[s][:, N_PH:][ok[s][:, N_PH:] > .5] * 10, [50, 90]).round(2)} kept {kept(M, s):.2f}' for a, s in (('items', train), ('sentences', test)))
    def kept(M, s): i = np.where(s)[0]; i = i[np.isin(i + 1, i)]; a, b = (T[i + 1] - T[i])[:, N_PH:] * 10, (M[i + 1] - M[i])[:, N_PH:] * 10; g = (ok[i] * ok[i + 1])[:, N_PH:] * (np.abs(a) > 2) > .5; return (a[g] * b[g]).sum() / (a[g] ** 2).sum()
    X = lambda q: jnp.array(np.c_[jaw, q, np.tile(NEUTRAL[5:9], (N, 1)), lar, np.tile(NEUTRAL[10:], (N, 1))]); print('disk and blade:', rep(np.array(base(X(q)))))
    for it in range(8):
        z = np.c_[jaw, q]; mu, sd = z[train].mean(0), z[train].std(0); u = (z - mu) / sd; lo, hi = np.percentile(u[train], [1, 99], axis=0); S = dict(mu=mu, sd=sd, lo=lo, hi=hi); A = np.array(jax.vmap(lambda y: shape_terms(y, S))(X(q))); D = T - np.array(base(X(q))); B = np.zeros((A.shape[1], n))
        m = A.shape[1]; H = np.zeros((m * n, m * n)); h = np.zeros(m * n); D2 = np.diff(np.eye(n), 2, axis=0); K = D2.T @ D2; R = np.diag(np.r_[1., np.full(5, 4.), np.full(10, 12.)])
        for j in range(n): w = ok[train, j]; i = slice(j * m, (j + 1) * m); H[i, i] = (A[train] * w[:, None]).T @ A[train] + R; h[i] = (A[train] * w[:, None]).T @ D[train, j]
        B = np.linalg.solve(H + SMOOTH * np.kron(K, (A[train].T @ A[train]) / train.sum()), h).reshape(n, m).T      # the correction varies smoothly along the tongue, also where few frames reach
        S['B'] = B; S = {a: jnp.array(b) for a, b in S.items()}; q, r = fit_tongue(jaw, lar, an, G, lambda y: widths(y, an)[:n] + shape_terms(y, S) @ S['B']); M = np.array(base(X(q)) + jax.vmap(lambda y: shape_terms(y, S) @ S['B'])(X(q))); print(it, rep(M), flush=True)
    np.savez('results/tongue_shape.npz', **{a: np.array(b) for a, b in S.items()}); rough = np.abs(np.diff(M, 2, axis=1))[test]; print('roughness of the model along the gridlines, cm, pharynx and front', np.percentile(rough[:, :N_PH - 2], [50, 95]).round(3), np.percentile(rough[:, N_PH + N_POL:], [50, 95]).round(3), 'traced front', np.nanpercentile(np.abs(np.diff(np.where(ok > 0, T, np.nan), 2, axis=1))[test][:, N_PH + N_POL:], [50, 95]).round(3)); print('largest correction, cm', np.abs(np.array(jax.vmap(lambda y: shape_terms(y, S) @ S['B'])(X(q)))).max(0).round(2))
