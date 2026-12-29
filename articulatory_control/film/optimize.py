"""Well-learned commands by gradient descent through the plant.

Same targets and tolerances as the DIVA learner, but the whole command trajectory is
optimized at once (kinematics, true formants, closures, effort). It stands for the end point of
learning when trial-by-trial credit assignment fails, as it does in the sentences."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.sentences import *
import os
DEEP = -.08      # closures: at least this far past the palate or the other lip, cm
SF = jnp.array([.04, .04, .06])      # tolerance of log F1 to F3: the error of formants computed from traced shapes (results/formants), not of the measurement alone
KN = 2      # command knots every 10 ms
SMOOTH = float(os.environ.get('SMOOTH', .2))      # weight of the commands' acceleration and velocity; 1 is the value used before the tongue was traced on single frames
def kin(U, x0):
    w = jnp.array(OMEGA)[:NO]
    def f(s, u): x, v = art_step(s[0], s[1], u, 0., DT, w); return (x, v), x
    return jax.lax.scan(f, (x0, jnp.zeros(NO)), U)[1]
def tformants(X): return jax.vmap(lambda q: jnp.log(formants_from_area(*area_function(jnp.concatenate([q, jnp.array(NEUTRAL[NO:])]), KNS))))(X)
SCO = jnp.array(SCALE[:NO]); hub = lambda r: jnp.sqrt(1 + r ** 2) - 1
def make(spec, x0, T, tolv, use_posture=True, wF=1.0):
    nk = T // KN + 2; tk = jnp.arange(T) / KN; i0 = jnp.floor(tk).astype(int); fr = (tk - i0)[:, None]; sub = jnp.arange(0, T, 2)
    obs = jnp.array([1. if j in OBS else 0. for j in range(NO)]); near = jax.scipy.signal.convolve(spec.wc.max(1), jnp.ones(9), 'same') > .5
    def U(P): Q = LOo + (HIo - LOo) * jax.nn.sigmoid(P); return Q[i0] * (1 - fr) + Q[i0 + 1] * fr
    def loss(P, true):
        u = U(P); X = kin(u, x0[:NO]); Z = jax.vmap(zout)(X); lp = jnp.mean((hub((X - spec.xref) / tolv) * obs).sum(1)) * (1. if use_posture else 0.)
        F = tformants(X[sub]) if true else Z[sub, :3]; lF = jnp.sum(hub((F - spec.F[sub]) / SF) * jnp.array([1., 1., .5]) * spec.wF[sub][:, None]) / (spec.wF[sub].sum() + 1) * 1.5 * wF
        c = Z[:, 3:]; ct = jnp.where(spec.c < 0, DEEP, spec.c); e = spec.wc * (jax.nn.relu(c - ct) + jax.nn.relu(ct - .15 - c)); fre = (1 - spec.wc) * jax.nn.relu(.25 - c) * (~near)[:, None]; lc = jnp.sum(e ** 2) / (spec.wc.sum() + 1) * 400 + jnp.mean(fre ** 2) * 60
        a = jnp.diff(u, n=2, axis=0) / SCO; b = jnp.diff(u, axis=0) / SCO; free = jnp.mean((((X - jnp.array(NEUTRAL[:NO])) / SCO) ** 2 * (1 - obs * use_posture)).sum(1))
        return lp + lF + lc + SMOOTH * (4. * jnp.mean((a ** 2).sum(1)) + .75 * jnp.mean((b ** 2).sum(1))) + .03 * free
    return U, loss, nk
def optimize(spec, x0, T, tolv, n1=700, n2=150, lr=.05, **kw):
    U, loss, nk = make(spec, x0, T, tolv, **kw); g = [jax.jit(jax.value_and_grad(lambda P, t=t: loss(P, t))) for t in (False, True)]
    ini = np.array(spec.xref) if kw.get('use_posture', True) else np.tile(np.array(x0[:NO]), (T, 1)); ini[:, 8] = NEUTRAL[8]
    k = np.clip(np.arange(nk) * KN + 8, 0, T - 1); p = np.clip((ini[k] - LO[:NO]) / (HI - LO)[:NO], .02, .98); P = jnp.array(np.log(p / (1 - p))); m = v = jnp.zeros_like(P); h = []
    for i in range(n1 + n2):
        L, G = g[i >= n1](P); m = .9 * m + .1 * G; v = .99 * v + .01 * G * G; s = lr * (.5 * (1 + np.cos(np.pi * i / (n1 + n2))) + .02); P = P - s * (m / (1 - .9 ** (i + 1))) / (jnp.sqrt(v / (1 - .99 ** (i + 1))) + 1e-9); h.append(float(L))
    return U(P), h
TB = float(os.environ.get('TB', .05))      # tolerance of the tongue body, cm (.08 before)
def tolerance(spec, m_ph=None, C=None):
    """Tighter than the learner's; the tongue height is freed where the tracer is weak (velar closures)."""
    t = np.tile(np.array([.04, TB, TB, 1.5 * TB, 1.5 * TB, .05, .05, .12, 1., .10]), (spec.F.shape[0], 1)); k = np.convolve(np.array(spec.wc)[:, 2], np.ones(13), 'same') > 0; t[k, 2] = .5; t[k, 1] = .25; return jnp.array(t)
def finish(S, x0, m, u, T):
    z = jnp.zeros((T, 13)); f = jnp.zeros(T); o = run('DIVA', S, u, x0, z, f, jax.random.PRNGKey(0), G0._replace(aud=0., som=0., tac=0.)); return o
def pack(o, S, m, u): st = {q: np.array(o[q]) for q in ('x', 'F', 'av', 'af', 'ah', 'm', 'p', 'voi', 'ug', 'uc', 'c')}; st.update(film=m['x'], u=np.array(u), Ft=np.exp(np.array(S.F)), wF=np.array(S.wF), t0=m['t0'], lag=m['lag'], vend=m['vend'], xref=np.array(S.xref), wc=np.array(S.wc)); return st
if __name__ == '__main__':
    import time; what = sys.argv[1]; tt = time.time()
    if what in '01':
        from film.fit_sentences import LAGS, report; si = int(what); mode = sys.argv[2]; S, x0, m = sent_spec(si, LAGS[si]); T = m['T']; u, h = optimize(S, x0, T, tolerance(S), use_posture=(mode == 'film')); o = finish(S, x0, m, u, T); d, F, cl = report(S, m, o)
        print('sentence', si + 1, mode, 'time %.0f' % (time.time() - tt), 'loss', round(h[0], 1), round(h[699], 2), round(h[-1], 2), 'rms cm', dict(zip([NAMES[i] for i in OBS], d.round(3).tolist())), 'F %', F.round(1)); print('closures', cl); st = pack(o, S, m, u); st.update(ph=m['ph'], seg=m['seg']); pickle.dump(st, open(f'{DATA}/opt_sent{si}_{mode}.pkl', 'wb'))
