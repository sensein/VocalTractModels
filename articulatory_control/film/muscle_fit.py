"""Muscle activations that move the jaw and tongue as in the film, their agreement with published recordings from tongue muscles, and how
far the film leaves them open. muscle_fit.py fit | redundancy | loops"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.fit_controller import *; from vt import muscles as M; from film.sentences import SEG; from film.fit_sentences import LAGS
KN = 4; TOL5 = jnp.array([.05, .08, .08, .10, .10])
def traj(t0, T, lag): t = t0 + np.arange(T) * DT; return np.stack([np.interp(t - lag, FT['t'], FX[:, m]) for m in range(5)] + [np.interp(t - lag, FT['t'], FX[:, 9])], 1)
def data():
    out = []
    for e, l in list(zip(EV, LAG_S))[:26]:
        S, x0, m = spec(e, l); n = e['item'].replace("'", ''); cvc = n[1] != 'ə'; on, off = e['v_on'] * .001, e['v_off'] * .001; ic, ir = m['ic'], m['ir']; out.append(dict(name=e['item'], X=traj(m['t0'], TT, l), vowel=n[1] if cvc else n[3], C=m['C'], v=(int((on + .35 * (off - on) - m['t0']) / DT), int((on + .65 * (off - on) - m['t0']) / DT)), c=(ic, ir), end=m['vend'] + 6))
    for i in (0, 1): a, b = SEG[i][0][1] - .12, SEG[i][-1][2] + .1; T = int((b - a) / DT); out.append(dict(name=f'sentence {i + 1}', X=traj(a, T, LAGS[i]), end=T, seg=[(p, int((x - a) / DT), int((y - a) / DT)) for p, x, y in SEG[i]]))
    return out
def fitter(cost=.02, n=700, lr=.06):
    """Gradient descent on activation knots every 20 ms: tracking error, squared activation, and its rate of change."""
    def up(P, T): tk = jnp.arange(T) / KN; i = tk.astype(int); f = (tk - i)[:, None]; return jax.nn.sigmoid(P[i] * (1 - f) + P[i + 1] * f)
    def sim(P, X): return M.run(up(P, len(X)), X[0, :5], lh=X[:, 5])
    def loss(P, X, w, bias): A = up(P, len(X)); Q = sim(P, X); e = (Q - X[:, :5]) / TOL5; return ((jnp.sqrt(1 + e ** 2) - 1).sum(1) * w).sum() / w.sum() + cost * (((A - bias) ** 2).sum(1) * w).sum() / w.sum() * 10 + .3 * (jnp.diff(P, axis=0) ** 2).mean()
    def go(X, w, P, bias):
        g = jax.grad(loss)
        def it(c, i): P, m, v = c; G = g(P, X, w, bias); G = G / jnp.maximum(1., jnp.linalg.norm(G) / 5); m = .9 * m + .1 * G; v = .99 * v + .01 * G ** 2; s = lr * (.5 * (1 + jnp.cos(jnp.pi * i / n)) + .02); return (P - s * (m / (1 - .9 ** (i + 1))) / (jnp.sqrt(v / (1 - .99 ** (i + 1))) + 1e-8), m, v), None
        P = jax.lax.scan(it, (P, jnp.zeros_like(P), jnp.zeros_like(P)), jnp.arange(n))[0][0]; return up(P, len(X)), sim(P, X)
    return go
def solve(D, cost=.02, seed=None, bias=0., n=700):
    go = fitter(cost, n); rng = np.random.default_rng(seed or 0); T = max(len(d['X']) for d in D); X = jnp.array(np.stack([np.r_[d['X'], np.repeat(d['X'][-1:], T - len(d['X']), 0)] for d in D])); w = jnp.array(np.stack([(np.arange(T) < d['end']) * 1. for d in D])); P = jnp.array(-2.5 + (rng.normal(size=(len(D), T // KN + 2, 10)) * .3 if seed is None else np.tile(rng.normal(size=(len(D), 1, 10)) * 1.2, (1, T // KN + 2, 1)))); A, Q = jax.jit(jax.vmap(go, (0, 0, 0, None)))(X, w, P, bias); return [np.array(a) for a in A], [np.array(q) for q in Q]
def rms(D, Q): return np.array([np.sqrt(((q[:d['end']][10:] - d['X'][:d['end'], :5][10:]) ** 2).mean(0)) for d, q in zip(D, Q)])
VOW = 'iɪɛæɑʊu'
def by_vowel(D, A): return {v: np.mean([a[d['v'][0]:d['v'][1]].mean(0) for d, a in zip(D, A) if d.get('vowel') == v], 0) for v in VOW}
if __name__ == '__main__':
    D = data(); I, S = D[:26], D[26:]; mode = sys.argv[1]
    if mode == 'fit':
        out = {}; A, Q = solve(I); As, Qs = solve(S); r, rs = rms(I, Q), rms(S, Qs); print('items rms cm', np.median(r, 0).round(3), 'sentences', rs.round(3).tolist()); V = by_vowel(I, A); print('activation in vowels (%)'); print('   ', ' '.join('%4s' % s for s in M.SH)); [print(v, ' ', ' '.join('%4.0f' % (100 * x) for x in a)) for v, a in V.items()]
        C = {}; [C.setdefault(d['C'], []).append(a[d['c'][0]:min(d['c'][1], d['end'])].mean(0)) for d, a in zip(I, A) if min(d['c'][1], d['end']) - d['c'][0] >= 8]          # only the part of a closure that the fit follows, at least 40 ms; print('in closures'); [print(c, ' ', ' '.join('%4.0f' % (100 * x) for x in np.mean(a, 0))) for c, a in C.items()]
        pickle.dump(dict(items=I, A=A, Q=Q, sent=S, As=As, Qs=Qs), open(f'{DATA}/muscles.pkl', 'wb')); json.dump(dict(items_rms=np.median(r, 0).tolist(), sentences_rms=rs.tolist(), muscles=M.SH, vowels={v: a.tolist() for v, a in V.items()}, closures={c: np.mean(a, 0).tolist() for c, a in C.items()}), open('results/muscles.json', 'w'), indent=1, ensure_ascii=False)
    if mode == 'redundancy':
        """Same movement from other starting points and with a preference for co-contraction; then the same push on the jaw and tongue."""
        K = [0, 2, 3, 5, 11, 14, 17, 21]; d = [I[k] for k in K]; R = []
        for nm, kw in (('least activation', dict(cost=.02)), ('random start 1', dict(cost=.0005, seed=1)), ('random start 2', dict(cost=.0005, seed=2)), ('random start 3', dict(cost=.0005, seed=3)), ('co-contraction', dict(cost=.02, bias=.4))): A, Q = solve(d, n=450, **kw); R.append((nm, A, Q)); print(nm, 'rms cm', np.median(rms(d, Q), 0).round(3), 'mean activation', np.mean([a[:q['end']].mean() for a, q in zip(A, d)]).round(2), flush=True)
        m = np.array([[a[q['v'][0]:q['v'][1]].mean(0) for a, q in zip(A, d)] for _, A, _ in R[1:4]]); print('spread of activation across random starts, vowel middle (%)', dict(zip(M.SH, (100 * m.std(0).mean(0)).round(0).tolist()))); base = np.array([a[q['v'][0]:q['v'][1]].mean(0) for a, q in zip(R[0][1], d)]); cor = [round(float(np.corrcoef(base[:, j], m.mean(0)[:, j])[0, 1]), 2) for j in range(10)]; print('agreement with least activation across items, r', dict(zip(M.SH, cor))); push = {}
        for nm, A, Q in (R[0], R[1], R[4]):
            dv = []
            for a, q, x in zip(A, d, Q): b = q['v'][0]; L = np.zeros((len(a), 5)); L[b:, 0] = .5; L[b:, 2] = -.5; y = np.array(M.run(jnp.array(a), jnp.array(q['X'][0, :5]), jnp.array(L), jnp.array(q['X'][:, 5]))); dv.append((y - x)[b + 20])
            push[nm] = np.mean(dv, 0).round(3).tolist(); print(nm, 'moved by a 0.5 N push after 100 ms (cm): jaw %.3f, tongue height %.3f' % (push[nm][0], push[nm][2]))
        json.dump(dict(rms={n: np.median(rms(d, Q), 0).tolist() for n, _, Q in R}, spread=dict(zip(M.SH, m.std(0).mean(0).tolist())), agreement=dict(zip(M.SH, cor)), push=push), open('results/muscle_redundancy.json', 'w'), indent=1)
    if mode == 'steps':
        """One constant command per phoneme. Muscles: ten activations. Position model: five targets, through the critically damped articulators of vt/plant.py.
        How much of the film's movement, and of the tongue's slide during /k/, comes from the body rather than from the command?"""
        w0 = jnp.array(OMEGA[:5]); T = TT; X = jnp.array(np.stack([d['X'] for d in I])); W = jnp.array(np.stack([(np.arange(T) < d['end']) * 1. for d in I])); cvc = np.array([len(d['name'].replace("'", '')) == 3 and d['name'].replace("'", '')[1] != 'ə' for d in I]); ic = np.array([d['c'][0] for d in I]); ir = np.array([d['c'][1] for d in I]); sil = np.where(cvc, 24, 30)
        edges = jnp.array(np.stack([np.where(cvc, sil, ic), np.where(cvc, ic, ir), np.where(cvc, ir, [d['end'] for d in I])], 1).astype(float))       # start of the second, third, and fourth command
        def gate(e, s): t = jnp.arange(T); g = jax.nn.sigmoid((t[:, None] - (e + 20 * jnp.tanh(s))[None]) / 1.); return jnp.concatenate([1 - g[:, :1], g[:, :1] - g[:, 1:2], g[:, 1:2] - g[:, 2:3], g[:, 2:3]], 1)
        def pos(p, X, e): U = gate(e, p[0, :3]) @ p[1:5, :5]; return jax.lax.scan(lambda s, u: (lambda n: (n, n[0]))((lambda x, v: art_step_(x, v, u))(*s)), (X[0, :5], jnp.zeros(5)), U)[1]
        def art_step_(x, v, u): e = x - u; k = v + w0 * e; ex = jnp.exp(-w0 * DT); return u + (e + k * DT) * ex, (v - w0 * k * DT) * ex
        def mus(p, X, e): return M.run(gate(e, p[0, :3]) @ jax.nn.sigmoid(p[1:5]), X[0, :5], lh=X[:, 5])
        res = {}
        for nm, f, ini in (('positions', pos, 0.), ('muscles', mus, -2.5)):
            def loss(p, X, w, e): q = f(p, X, e); r = (q - X[:, :5]) / TOL5; return ((jnp.sqrt(1 + r ** 2) - 1).sum(1) * w).sum() / w.sum() + .01 * (p[1:5] ** 2).mean() + .02 * (p[0] ** 2).mean()
            def go(X, w, e, n=700, lr=.06):
                g = jax.grad(loss); p = jnp.full((5, 10), ini).at[0].set(-.5)
                def it(c, i): p, m, v = c; G = g(p, X, w, e); G = G / jnp.maximum(1., jnp.linalg.norm(G) / 5); m = .9 * m + .1 * G; v = .99 * v + .01 * G ** 2; s = lr * (.5 * (1 + jnp.cos(jnp.pi * i / n)) + .02); return (p - s * (m / (1 - .9 ** (i + 1))) / (jnp.sqrt(v / (1 - .99 ** (i + 1))) + 1e-8), m, v), None
                p = jax.lax.scan(it, (p, jnp.zeros_like(p), jnp.zeros_like(p)), jnp.arange(n))[0][0]; return p, f(p, X, e)
            p, Q = jax.jit(jax.vmap(go))(X, W, edges); Q = np.array(Q); r = rms(I, Q); res[nm] = dict(rms=np.median(r, 0).round(4).tolist()); print(nm, 'rms cm', np.median(r, 0).round(3), flush=True); res[nm]['Q'] = Q
        for i, d in enumerate(I):
            if d['C'] != 'k' and not d['name'].endswith('k'): continue
            a, b = (ic[i], ir[i]) if not (len(d['name'].replace("'", '')) == 5) else (ic[i], ir[i]); a, b = a + 1, b; g = lambda Z: (Z[b, 1] - .15 * Z[b, 0]) - (Z[a, 1] - .15 * Z[a, 0]); print(d['name'], 'forward slide of the tongue body in the closure (cm): film %.2f' % g(d['X']), ' '.join('%s %.2f' % (k, g(v['Q'][i])) for k, v in res.items())); [v.setdefault('slide', {}).update({d['name']: [round(float(g(d['X'])), 3), round(float(g(v['Q'][i])), 3)]}) for v in res.values()]
        [v.pop('Q') for v in res.values()]; json.dump(res, open('results/muscle_steps.json', 'w'), indent=1, ensure_ascii=False)
