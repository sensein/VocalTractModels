"""Stored commands blended with those of the sounds before and after: a share of each neighbor's command is mixed into every sound, one pair of shares for consonants and one for vowels
(four values). Learned from the items and tested on the sentences, and from one sentence and tested on the other. Exploratory: written after film/posture_residual.py had shown that
the next sound explains part of what is left. Writes results/neighbors.json"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); sys.argv = sys.argv[:1] + ['none']
from film.posture_choice import *
def mix(P, live, con, q):
    """P: stored commands of one utterance (n, 16); q: shares (consonant before, after, vowel before, after)."""
    b = jnp.concatenate([P[:1], P[:-1]]); n = jnp.sum(live); a = jnp.concatenate([P[1:], P[-1:]]); a = jnp.where((jnp.arange(len(P)) >= n - 1)[:, None], P, a); qb, qa = jnp.where(con, q[0], q[2])[:, None], jnp.where(con, q[1], q[3])[:, None]; return P + qb * (b - P) + qa * (a - P)
mixes = jax.vmap(mix, in_axes=(0, 0, 0, None))
if __name__ == '__main__':
    S, P = stored(); known = S['known']; idx = {p: i for i, p in enumerate(known)}; CI = lagged(); R = tokens(CI, known); M3 = regions(R, known, 1.); CS, ES = sentence_set(known, idx); is_c = jnp.array([p in CC for p in known]); out = {}
    def cons(C): n = max(len(phones(c['seg'], known)) for c, _ in C); return jnp.stack([is_c[script(c, l, known, n)['i']] for c, l in C])
    D = {'items': (bundle(CI, [film_case(c, l) for c, l in CI], known, M3, P), cons(CI)), 'sentence 1': (bundle(CS[:1], ES[:1], known, M3, P), cons(CS[:1])), 'sentence 2': (bundle(CS[1:], ES[1:], known, M3, P), cons(CS[1:]))}; tm = jnp.array(S['tm'])
    st = {k: jax.jit(jax.value_and_grad(lambda q, B=B, c=c: static_error(mixes(B[1], B[6], c, q), B[7], B[8]))) for k, (B, c) in D.items()}
    for src in ('none', 'items', 'sentence 1', 'sentence 2'):
        q = np.zeros(4)
        if src != 'none': r = minimize(lambda x: (lambda v, g: (float(v), np.array(g, float)))(*st[src](jnp.array(x))), q, jac=True, method='L-BFGS-B', bounds=[(-.2, .8)] * 4, options=dict(maxiter=30)); q = r.x
        o = out[f'learned from {src}'] = dict(shares=q.round(2).tolist(), static={k: round(float(f(jnp.array(q))[0]), 2) for k, f in st.items()})
        for i in (0, 1): B, c = D[f'sentence {i + 1}']; o[f'sentence {i + 1}'] = whole(mixes(B[1], B[6], c, jnp.array(q))[0], *CS[i], ES[i], known, idx, tm, R)
        print(src, o, flush=True)
    folds_ = []
    for f in range(NF):          # items left out, shares learned without them
        S, P = stored(f); kn = S['known']; known = kn; idx = {p: i for i, p in enumerate(kn)}; is_c = jnp.array([p in CC for p in kn]); o_ = S['out']; tr = [i for i in range(len(CI)) if i not in o_]; R = tokens(CI, kn); M3 = regions(R, kn, 1., leave=o_); EI = [film_case(c, l) for c, l in CI]; B = bundle([CI[i] for i in tr], [EI[i] for i in tr], kn, M3, P); c = cons([CI[i] for i in tr]); g = jax.jit(jax.value_and_grad(lambda q: static_error(mixes(B[1], B[6], c, q), B[7], B[8]))); q = minimize(lambda x: (lambda v, g: (float(v), np.array(g, float)))(*g(jnp.array(x))), np.zeros(4), jac=True, method='L-BFGS-B', bounds=[(-.2, .8)] * 4, options=dict(maxiter=30)).x
        T = [CI[i] for i in o_]; B = bundle(T, [EI[i] for i in o_], kn, M3, P); U = mixes(B[1], B[6], cons(T), jnp.array(q)); J, ON, CO = pack([c for c, _ in T], kn, idx)
        for k, i in enumerate(o_): h = lambda u: judge(u, *CI[i], EI[i], ON[k], CO[k], jnp.array(S['tm']))[0]['mm']; folds_.append((h(U[k][:len(J[k])]), h(P[J[k]])))
    out['items left out, mm'] = dict(blended=round(float(np.mean([a for a, _ in folds_])), 2), stored=round(float(np.mean([b for _, b in folds_])), 2)); print(out['items left out, mm']); json.dump(out, open('results/neighbors.json', 'w'), indent=1)
