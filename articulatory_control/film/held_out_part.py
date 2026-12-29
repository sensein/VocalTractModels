"""Can the deformable tongue predict a part of the contour that it is not shown? For every sound the root or the blade with the tip is kept out of the fit,
and the mesh with the smallest effort fills it in. Beside it: the mean contour, and a linear prediction from the rest of the contour learned on the other words.
held_out_part.py PART PARTS | report -> results/hydrostat_held_out.json"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.fit_hydrostat import *; PART_ = {'root': (0, 13), 'blade and tip': (27, 40)}
def dist(P, L): f = np.stack([np.interp(np.linspace(0, len(P) - 1, 500), np.arange(len(P)), P[:, i]) for i in (0, 1)], 1); return 10 * np.hypot(*(L[:, None] - f[None]).transpose(2, 0, 1)).min(1)
if __name__ == '__main__':
    F = targets(); K = list(F); word = np.array([F[k].split(',')[0] for k in K])
    if sys.argv[1] != 'report':
        m = make(); out = {}
        for n, q in PART_.items():
            f = solver(m, drop=q, steps=11)
            for k in K[int(sys.argv[1])::int(sys.argv[2])]: x = np.array(f(jnp.array(cm(LINE[k])), jnp.array(SE[k]), jnp.array(fixed(m, k)), jnp.array(m.X, float), jnp.full(len(MUS), .02))[0]); out[f'{n}|{k}'] = dist(x[np.array(m.top)], cm(LINE[k])[q[0]:q[1]])
        np.savez(f'{DATA}/fe/held{sys.argv[1]}.npz', **out)
    else:
        import glob; D = {}; [D.update(np.load(f)) for f in glob.glob(f'{DATA}/fe/held?.npz')]; C = np.stack([cm(LINE[k])[:40] for k in K]); res = {}; J = np.stack([np.r_[fixed(make(), k)[[0, 1, 3]].ravel()] for k in K]) if False else None
        for n, (a, b) in PART_.items():
            i = np.arange(40); inn = (i >= a) & (i < b); X = C[:, ~inn][:, ::2].reshape(len(K), -1); Y = C[:, inn].reshape(len(K), -1); lin, mean = [], []
            for w in dict.fromkeys(word): tr, te = word != w, word == w; mx, my = X[tr].mean(0), Y[tr].mean(0); A = X[tr] - mx; B = np.linalg.solve(A.T @ A + .3 * np.eye(A.shape[1]), A.T @ (Y[tr] - my)); full = lambda y: np.concatenate([y.reshape(-1, 2)]); lin += [dist(full(my + (x - mx) @ B), y.reshape(-1, 2)) for x, y in zip(X[te], Y[te])]; mean += [dist(full(my), y.reshape(-1, 2)) for y in Y[te]]
            pc = lambda v: np.percentile(np.concatenate(v), [50, 90]).round(2).tolist(); res[n] = dict(mesh=pc([D[f'{n}|{k}'] for k in K if f'{n}|{k}' in D]), linear_prediction_from_other_words=pc(lin), mean_contour=pc(mean))
        json.dump(res, open('results/hydrostat_held_out.json', 'w'), indent=1); print(res)
