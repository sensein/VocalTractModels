"""How is a posture chosen inside a target region? Three forms of preference with few values, on top of the regions of film/regions.py: the command stored for the sound (as in
DIVA's feedforward part), a habitual posture of the speaker, and unequal costs of moving. Values are learned from the single items and tested on the sentences, from one sentence and
tested on the other, and from both (for understanding only). The measure for learning is the distance of the resting surface from the traced contour in the middle of each covered
sound; the test is the whole movement, as before.
posture_choice.py learn FORM SOURCE (items | s0 | s1 | both) | folds FORM | report"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); ARG = sys.argv[1:]; sys.argv = sys.argv[:1] + ['none']
from film.regions import *; from film.region_coverage import groups; from scipy.optimize import minimize
#              prev  home  store jaw  outer inner      (weights of the pulls; factors on the cost of changing jaw and hyoid, muscles from outside, muscles inside)
TH0 = np.array([.05, 0., 0., 1., 1., 1.]); FORMS = {'plain': [], 'stored command': [0, 2], 'habitual posture': [0, 1], 'cost of moving': [3, 4, 5], 'stored command and habitual posture': [0, 1, 2]}; START = {0: .05, 1: .05, 2: .05, 3: 1., 4: 1., 5: 1.}
OUT_ = np.array([TS.index(s) for s in ('GGp', 'GGa', 'SG', 'HG', 'MH')]); FAC = np.r_[np.where(np.isin(np.arange(NA), OUT_), 4, 5), np.full(4, 3)]
def res_(u, prev, home, store, mid, half, lips, lh, th):
    s = out_of(squash(u), lips, lh); d = s - mid; v = jnp.sign(d) * jax.nn.relu(jnp.abs(d) - half) / TOLF; v = v / jnp.sqrt(1 + (v / 6) ** 2); m = th[FAC]
    return jnp.concatenate([v, jnp.sqrt(th[0]) * m * WU * (u - prev), jnp.sqrt(th[1]) * WU * (u - home), jnp.sqrt(th[2]) * WU * (u - store), jnp.sqrt(.02) * WU[:NA] * u[:NA], 30. * (u - squash(u))])
def chain(u0, home, store, mid, half, lips, lh, live, th):
    """Commands of one utterance, one after the other."""
    def f(p, x):
        st, m_, h_, l_, y_, on = x; r = lambda u: res_(u, p, home, st, m_, h_, l_, y_, th); S = jnp.concatenate([jnp.stack([p, st]), STARTS[:1]]); V = jax.vmap(lambda q: lm(r, q, 12))(S); u = V[jnp.nan_to_num(jax.vmap(lambda u: (r(u) ** 2).sum())(V), nan=1e12).argmin()]; u = jnp.where(on, u, p); return u, u
    return jax.lax.scan(f, u0, (store, mid, half, lips, lh, live))[1]
batch = jax.jit(jax.vmap(chain, in_axes=(0, None, 0, 0, 0, 0, 0, 0, None)))
def off(u, L): P = surface(rest(u[:NA], u[NA:]))[:NT]; q, _, _ = nearest(L, P); return 10 * jnp.sqrt(((q - L) ** 2).sum(1) + 1e-9).mean()
@jax.jit
def static_error(U, L, w): return (jax.vmap(jax.vmap(jax.vmap(off, in_axes=(None, 0))))(U, L).mean(2) * w).sum() / w.sum()
def bundle(C, E, known, M3, P):
    """Arrays for a set of utterances: regions, stored commands, lips, larynx, traced contours in the middle of each sound."""
    n = max(len(phones(c['seg'], known)) for c, _ in C); B = []
    for (c, l), e in zip(C, E):
        s = script(c, l, known, n); i = s['i']; q = phones(c['seg'], known); L_ = np.zeros((n, 2, 40, 2)); w = np.zeros(n)
        for k, (p, a, b) in enumerate(q): f = np.clip(np.round((np.array([a + .45 * (b - a), a + .7 * (b - a)]) - l) * FPS).astype(int) - 48, 0, len(LINE) - 1); L_[k] = cm(LINE[f])[:, :40]; w[k] = 1
        B.append((jnp.concatenate([jnp.full(NA, .02), f4(e['j'][0])]), P[i], M3[0][i], M3[1][i], s['lips'], s['lh'], s['live'], f4(L_), f4(w)))
    return tuple(jnp.stack(v) for v in zip(*B))
def cmds(B, home, th): return batch(B[0], home, B[1], B[2], B[3], B[4], B[5], B[6], f4(th))
def fit(form, B, home, n=45):
    ix = FORMS[form]; th = lambda x: (lambda t: (t.__setitem__(ix, np.exp(np.clip(x, -8, 3))), t)[1])(TH0.copy()) if ix else TH0.copy(); f = lambda x: float(static_error(cmds(B, home, th(x)), B[7], B[8]))
    if not ix: return TH0, f([]), f([])
    x0 = np.log([START[i] for i in ix]); sim = np.vstack([x0] + [x0 + 1.5 * np.eye(len(ix))[k] for k in range(len(ix))]); r = minimize(f, x0, method='Nelder-Mead', options=dict(maxfev=n, initial_simplex=sim, xatol=.1, fatol=.003)); return th(r.x), f([]) if False else float(static_error(cmds(B, home, TH0), B[7], B[8])), float(r.fun)
def stored(f=NF): S = pickle.load(open(f'{DATA}/shared_fe_{f}_effort.pkl', 'rb')); return S, dec(jnp.array(S['P']))
def sentence_set(known, idx):
    C = [(case([s for s in SEG[i]], LAGS[i], f'sentence {i + 1}'), LAGS[i]) for i in (0, 1)]; return C, [film_case(c, l, 130) for c, l in C]
def whole(U, c, l, e, known, idx, tm, R):
    """Error of the whole movement: all frames, covered sounds, and sounds without a region; formants and closures."""
    J, ON, CO = pack([c], known, idx); r, z, V, j = judge(U[:len(J[0])], c, l, e, ON[0], CO[0], tm); f = np.array(r['per_frame']); g, _ = groups(c, e, R, known); cov = np.isin(g, ('often', 'rare')); return dict(all=round(float(f.mean()), 2), covered=round(float(f[cov].mean()), 2), without_region=round(float(f[g == 'none'].mean()), 2), F=np.median(np.reshape(r['F'], (-1, 3)), 0).round(1).tolist(), closed=f"{sum(q < 1 for _, q in r['closures'])} of {len(r['closures'])}", highest_percent=np.percentile(100 * V[:, :NA].max(1), [50, 100]).round(0).tolist())
if __name__ == '__main__' and ARG[0] == 'learn':
    form, src = ARG[1:3]; S, P = stored(); known = S['known']; idx = {p: i for i, p in enumerate(known)}; CI = lagged(); R = tokens(CI, known); M3 = regions(R, known, 1.); home = P.mean(0); CS, ES = sentence_set(known, idx); BI = bundle(CI, [film_case(c, l) for c, l in CI], known, M3, P); BS = [bundle([c], [e], known, M3, P) for c, e in zip(CS, ES)]
    def both(th): return sum(float(static_error(cmds(b, home, th), b[7], b[8])) for b in BS) / 2
    if src == 'both':
        ix = FORMS[form]; th = lambda x: (lambda t: (t.__setitem__(ix, np.exp(np.clip(x, -8, 3))), t)[1])(TH0.copy()); x0 = np.log([START[i] for i in ix]); sim = np.vstack([x0] + [x0 + 1.5 * np.eye(len(ix))[k] for k in range(len(ix))]); r = minimize(lambda x: both(th(x)), x0, method='Nelder-Mead', options=dict(maxfev=45, initial_simplex=sim, xatol=.1, fatol=.003)); T_, a, b = th(r.x), both(TH0), float(r.fun)
    else: T_, a, b = fit(form, dict(items=BI, s0=BS[0], s1=BS[1])[src], home)
    o = dict(form=form, source=src, values=T_.round(4).tolist(), fitted=len(FORMS[form]), static_before=round(a, 3), static_after=round(b, 3), static_items=round(float(static_error(cmds(BI, home, T_), BI[7], BI[8])), 3), static_sentences=[round(float(static_error(cmds(x, home, T_), x[7], x[8])), 3) for x in BS]); tm = jnp.array(S['tm'])
    for i in (0, 1): o[f'sentence {i + 1}'] = whole(cmds(BS[i], home, T_)[0], *CS[i], ES[i], known, idx, tm, R)
    if form == 'plain':
        for i in (0, 1): J, _, _ = pack([CS[i][0]], known, idx); o[f'sentence {i + 1}, stored command alone'] = whole(P[J[0]], *CS[i], ES[i], known, idx, tm, R)
    json.dump(o, open(f'{DATA}/choice_{form.replace(" ", "_")}_{src}.json', 'w')); print(json.dumps(o))
if __name__ == '__main__' and ARG[0] == 'folds':          # values learned without the left-out items, tested on them
    form = ARG[1]; CI = lagged(); EI = [film_case(c, l) for c, l in CI]; mm, m0, mc = [], [], []
    for f in range(NF):
        S, P = stored(f); known = S['known']; idx = {p: i for i, p in enumerate(known)}; out_ = S['out']; tr = [i for i in range(len(CI)) if i not in out_]; R = tokens(CI, known); M3 = regions(R, known, 1., leave=out_); home = P.mean(0); T_, _, _ = fit(form, bundle([CI[i] for i in tr], [EI[i] for i in tr], known, M3, P), home, 25); B = bundle([CI[i] for i in out_], [EI[i] for i in out_], known, M3, P); J, ON, CO = pack([CI[i][0] for i in out_], known, idx); U, U0 = cmds(B, home, T_), cmds(B, home, TH0)
        for k, i in enumerate(out_): g = lambda u: judge(u, *CI[i], EI[i], ON[k], CO[k], jnp.array(S['tm']))[0]['mm']; mm.append(g(U[k][:len(J[k])])); m0.append(g(U0[k][:len(J[k])])); mc.append(g(P[J[k]]))
    o = dict(form=form, left_out=round(float(np.mean(mm)), 3), plain=round(float(np.mean(m0)), 3), stored_alone=round(float(np.mean(mc)), 3)); print(o); json.dump(o, open(f'{DATA}/choice_folds_{form.replace(" ", "_")}.json', 'w'))
