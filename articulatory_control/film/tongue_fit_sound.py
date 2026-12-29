"""Muscle commands of the deformable tongue fitted to the film's sound as well as to its picture. Fitted to the picture alone (within 1.6 to 2.1 mm) the vowels came out as others: formants depend on narrow places,
where 1 to 2 mm matter. Here the commands (12 muscles, four numbers for jaw and hyoid, one set every 30 ms) also bring the spectrum's envelope in vowels, glides, and liquids to the film's, 150 to 3,600 Hz, after a source
and recording spectrum that is the same all the time. Lips, larynx height, and velum come from the film.
Two things that a side view cannot show are fitted to the sound too: how wide the lips are open (one factor per phoneme), and the space under the tongue in the r of "her".
tongue_fit_sound.py SENTENCE WEIGHT_PICTURE WEIGHT_SOUND NAME"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); MINE = sys.argv[1:]; sys.argv = sys.argv[:1] + ['none']
from film.regions import *; from film.say import *; from film.compare_sound import ref; from vt.acoustics import WM, WB, WK, NAS_A, NAS_L, RHO, C as CS; from vt.geometry import N_LIP
from scipy.linalg import solve_toeplitz
FG = np.r_[np.arange(150, 1000, 50), np.arange(1000, 2000, 80), np.arange(2000, 3601, 130)].astype(float); SON = VOWELS | {'l', 'w', 'j', 'n', 'v'}
def envelope(si, order=13, win=.026):
    """Envelope of the film's spectrum (dB) by linear prediction, every 5 ms, and where it is used."""
    q = Q_[si]; r = signal.resample_poly(sent(si), 11025, FS); sr = 11025; pre = np.r_[r[0], r[1:] - .95 * r[:-1]]; n = int(win * sr); w = np.hanning(n); T = len(q['x']); E = np.zeros((T, len(FG))); z = np.exp(-2j * np.pi * np.outer(FG / sr, np.arange(order + 1)))
    for t in range(T):
        c = int(t * .005 * sr); x = pre[max(c - n // 2, 0):c - n // 2 + n]; x = np.pad(x, (0, n - len(x))) * w; a = np.correlate(x, x, 'full')[n - 1:n + order]; a[0] = a[0] * 1.0002 + 1e-9; h = solve_toeplitz(a[:-1], a[1:]); E[t] = 10 * np.log10(max(a[0] - h @ a[1:], 1e-12)) - 20 * np.log10(abs(z @ np.r_[1, -h])) - 20 * np.log10(abs(1 - .95 * np.exp(-2j * np.pi * FG / sr)))
    k = q['t0'] + np.arange(T) * .005; u = np.zeros(T)
    for p, a, b in SEG[si]:
        if p in SON: u[(k > a + .004) & (k < b - .004)] = 1.
    return E, u
def chain(w, A, L, loss=1.):
    S = 2 * jnp.sqrt(jnp.pi * A); R = loss * S * L / A ** 2 * jnp.sqrt(w * RHO * 1.86e-4 / 2); Z = R + 1j * w * RHO * L / A; Y = S * L * .4 / (RHO * CS ** 2) * jnp.sqrt(5.5e-5 * w / (.48 * RHO)) + 1j * w * A * L / (RHO * CS ** 2) + S * L / (WB + 1j * w * WM + WK / 1j / w); g = jnp.sqrt(Z * Y); zc = jnp.sqrt(Z / Y); return tuple(v.astype(jnp.complex64) for v in (jnp.cosh(g), zc * jnp.sinh(g), jnp.sinh(g) / zc))
def line_(w, A, L, loss=1.):
    a, b, c = chain(w, A[:, None], L[:, None], loss)
    def f(M, q): a, b, c = q; return (M[0] * a + M[1] * c, M[0] * b + M[1] * a, M[2] * a + M[3] * c, M[2] * b + M[3] * a), None
    o = jnp.ones(len(w), jnp.complex64); return jax.lax.scan(f, (o, 0 * o, 0 * o, o), (a, b, c))[0]
def zrad(w, A): k = w / CS * jnp.sqrt(A / jnp.pi); return RHO * CS / A * (k ** 2 / 4 + 1j * 8 * k / 3 / jnp.pi)
W_ = f4(2 * np.pi * FG); NA_ = f4(td.NOSE_A); NL_ = f4(td.NOSE_L)
def gain_db(A, L, vel, nose=NA_):
    """Level (dB) of the lip and nostril flow for unit glottal flow, on the grid FG."""
    A = jnp.maximum(A, .01); Zr = zrad(W_, A[-1]); M = line_(W_, A[td.NV:], L[td.NV:]); d = M[2] * Zr + M[3]; Zf = (M[0] * Zr + M[1]) / d; An = nose.at[0].set(jnp.maximum(vel, .02)); Mn = line_(W_, An, NL_, 4.); Zq = zrad(W_, An[-1]); dn = Mn[2] * Zq + Mn[3]; Zn = (Mn[0] * Zq + Mn[1]) / dn; o = jax.nn.sigmoid((vel - .04) / .01); Yn = o / Zn; Zp = 1 / (1 / Zf + Yn); t = Zp / Zf / d + Zp * Yn / dn; M0 = line_(W_, A[:td.NV], L[:td.NV]); H = t / (M0[2] * Zp + M0[3]); return 10 * jnp.log10(jnp.abs(H) ** 2 + 1e-8)
SRC = f4(np.stack([np.interp(np.log2(FG / 150), k, np.eye(6)[i]) for i in range(6) for k in [np.linspace(0, np.log2(24), 6)]], 1))
NG_ = 3 + 1 + len(td.NOSE_A)          # constants of the speaker: throat, mouth, and larynx tube (log factors of the area), velum port, nose
def constants(g): g = 1. * jnp.tanh(g / 1.); return jnp.concatenate([jnp.full(3, g[2]), jnp.full(16, g[0]), jnp.full(23, g[1])]), jnp.exp(1.5 * g[3]), NA_ * jnp.exp(g[4:])
def extra(A, a, b, g=0.): return (A * jnp.exp(constants(g)[0]) if not isinstance(g, float) else A).at[-2:].multiply(jnp.exp(a)).at[34:39].add(b)
def fit(si, wp=1., ws=1., n=350, KN=5, effort=3., start=None, fixed=None):
    L_, _, known, idx = setup(); lag = LAGS[si]; K = pickle.load(open(f'{DATA}/regions_sentence{si}_1.0_0.05.pkl', 'rb')); c = K['case']; e = film_case(c, lag, 130); d = {k: v[0] for k, v in pile([e]).items()}; T = len(c['y']); q = Q_[si]; tc = c['t0'] + np.arange(T) * DT; V0 = np.asarray(K['keep']['nearest to the film without regions']['V']); nk = T // KN + 2; g0 = d['j'][0]
    tk = np.arange(T) / KN; i0 = tk.astype(int); fr = f4(tk - i0)[:, None]; U0 = np.stack([np.interp(np.arange(nk) * KN, np.arange(T), v) for v in V0.T], 1); to = lambda U: np.concatenate([np.log(np.clip(U[:, :NA], .01, .95) / (1 - np.clip(U[:, :NA], .01, .95))), np.arctanh(np.clip(U[:, NA:] / 3, -.95, .95))], 1); lips, lh = map(f4, extras(tc, lag)); tq = q['t0'] + np.arange(len(q['x'])) * .005; E, u = envelope(si); E = np.stack([np.interp(tc, tq, v) for v in E.T], 1); u = np.interp(tc, tq, u); vel = np.interp(tc, tq, q['x'][:, 8]); ii = np.where(u[::2] > 0)[0] * 2; E, u, vl, lp, l_ = f4(E[ii]), f4(u[ii]), f4(vel[ii]), lips[ii], lh[ii]; mel_w = f4(1 / (1 + FG / 1200)); mel_w = mel_w / mel_w.sum()
    s0 = SEG[si]; cl = np.zeros((T, 2))
    for p, a, b in s0:
        if p in ('t', 'd', 'n', 's', 'z', 'ʃ', 'l'): cl[(tc >= a) & (tc < b), 0] = 1
        if p in ('k', 'g'): cl[(tc >= a) & (tc < b), 1] = 1
    cl = f4(cl); SM = np.zeros((T, len(s0)))
    for k, (p, a, b) in enumerate(s0): SM[:, k] = np.clip(np.minimum((tc - a + .02) / .04, (b + .02 - tc) / .04), 0, 1)
    SM = SM / np.maximum(SM.sum(1, keepdims=True), 1.); RS = f4(np.array([p == 'ɚ' for p, _, _ in s0], float)); SM = f4(SM)
    IX = jnp.array([sorted(set(x[0].rstrip('+') for x in s0)).index(x[0].rstrip('+')) for x in s0]); PN = sorted(set(x[0].rstrip('+') for x in s0))
    def unseen(q): return SM @ (.8 * jnp.tanh(q['lw']))[IX], (SM @ RS) * 4 * jax.nn.sigmoid(q['sb'])          # log factor of the lip area; area added under the tongue, cm^2
    gl = lambda q: q['g'] if fixed is None else f4(fixed)
    def path(P): U = dec(P); V = U[i0] * (1 - fr) + U[i0 + 1] * fr; return V, play(V, V[0, :NA], g0)
    A0, _ = airway_of(start, si) if start is not None else airway_of(dict(z=K['keep']['nearest to the film without regions']['z'], j=K['keep']['nearest to the film without regions']['j'], case=c), si); lo, hi = limits(A0, si); at_ = lambda v: f4(np.stack([np.interp(tc[ii], tq, x) for x in v.T], 1)); lo, hi = at_(lo), at_(hi)
    def sound_(z, j, s, o, g):
        _, vf, nose = constants(g)
        def one(z, j, l, h, v, a, b, lo, hi): (A, L), _ = tract(surface(z)[:NT], jaw(j), h, l); A = extra(A, a, b, g) - .006; A = jnp.minimum(lo + .04 * jax.nn.softplus((A - lo) / .04), hi); return gain_db(A, L, v * vf, nose)
        G = jax.vmap(one)(z[ii], j[ii], lp, l_, vl, o[0][ii], o[1][ii], lo, hi) + (SRC @ s)[None]; D = E - G; return D - (D * mel_w).sum(1, keepdims=True)
    def loss(q):
        V, (z, j) = path(q['P']); D = sound_(z, j, q['s'], unseen(q), gl(q)) / 5.; hs = ((jnp.sqrt(1 + D ** 2) - 1) * mel_w).sum(1) @ u / u.sum(); g_ = jax.vmap(lambda z, c: c[0] * jax.nn.relu(gap(surface(z), 12, NT) - .06) + c[1] * jax.nn.relu(gap(surface(z), 3, 14) - .06))(z[::2], cl[::2]).mean()
        return wp * (fit_error(z, j, d, V)) + effort * (V[:, :NA] ** 2).sum(1).mean() + 4 * ws * hs + 10 * g_ + .02 * (jnp.diff(q['P'], axis=0) ** 2).sum(1).mean() + .0005 * (q['s'] ** 2).mean() + .02 * (q['lw'] ** 2).mean() + .3 * (q['g'][:4] ** 2).mean() + .05 * (q['g'][4:] ** 2).mean() + .1 * (jnp.diff(q['g'][4:]) ** 2).mean()
    q_, h = jax.jit(lambda q: adam(loss, q, n, .04))(dict(P=f4(to(U0)), s=f4(-np.linspace(0, 40, 6)), lw=jnp.zeros(len(PN)), sb=f4(-1.), g=jnp.zeros(NG_))); V, (z, j) = jax.jit(path)(q_['P']); D = np.array(sound_(z, j, q_['s'], unseen(q_), gl(q_))); R = judge_(z, e, c); print(si + 1, 'loss', float(np.ravel(h)[0]), float(np.ravel(h)[-1]), R, 'spectrum off, dB', round(float((abs(D) * np.array(mel_w)).sum(1) @ np.array(u) / np.array(u).sum()), 2), 'source', np.array(q_['s']).round(0), 'highest activation %', (100 * np.percentile(np.array(V)[:, :NA].max(1), [50, 90, 100])).round(0), flush=True); return dict(z=np.array(z), j=np.array(j), V=np.array(V), s=np.array(q_['s']), case=c, D=D, R=R, unseen=[np.array(v) for v in unseen(q_)], lw={p: round(float(np.exp(.8 * np.tanh(v))), 2) for p, v in zip(PN, np.array(q_['lw']))}, g=np.array(gl(q_)), under=float(4 * jax.nn.sigmoid(q_['sb'])))
def judge_(z, e, c): r = measure(np.array(z), None, e, c); return dict(mm=round(float(r['mm']), 2), p50_90=np.round(r['p50_90'], 2).tolist(), closures=(sum(g < 1 for _, g in r['closures']), len(r['closures'])))
def airway_of(K, si):
    """Areas and lengths at the control steps of the sound."""
    q = Q_[si]; t = q['t0'] + np.arange(len(q['x'])) * .005; tc = K['case']['t0'] + np.arange(len(K['z'])) * DT; at = lambda v: f4(np.stack([np.interp(t, tc, x) for x in np.asarray(v).T], 1)); lips, lh = extras(t, LAGS[si]); a, b = (at(v[:, None])[:, 0] for v in K.get('unseen', (np.zeros(len(tc)), np.zeros(len(tc))))); g = f4(K['g']) if 'g' in K else 0.; (A, L), _ = jax.jit(jax.vmap(lambda z, j, l, h: tract(surface(z)[:NT], jaw(j), h, l)))(at(K['z']), at(K['j']), f4(lips), f4(lh)); A = jax.vmap(lambda A, a, b: extra(A, a, b, g))(A, a, b); return np.array(A), np.array(L)
def say_fit(K, si, **k):
    A, L = airway_of(K, si); _, vf, nose = constants(f4(K['g'])) if 'g' in K else (0, 1., NA_); return A, L, say(si, A, L, vel=Q_[si]['x'][:, 8] * float(vf), nose=(np.array(nose), td.NOSE_L), **k)
if __name__ == '__main__':
    si, wp, ws, nm = int(MINE[0]), float(MINE[1]), float(MINE[2]), MINE[3]; load = lambda n: pickle.load(open(f'{DATA}/fitsound_{n}_{si}.pkl', 'rb')) if n and n != '-' else None; more = MINE[4:] + ['-', '-']; other = pickle.load(open(f'{DATA}/fitsound_{more[1]}_{1 - si}.pkl', 'rb'))['g'] if more[1] != '-' else None
    K = fit(si, wp, ws, start=load(more[0]), fixed=other); A, L, (y, o) = say_fit(K, si); pickle.dump(dict(K, A=A, L=L, y=y, c=o['c'], p=o['p']), open(f'{DATA}/fitsound_{nm}_{si}.pkl', 'wb')); print(si + 1, nm, 'estoi', round(estoi(sent(si), y), 3), 'dist', round(float(dist(y, sent(si))[0]), 2), 'under the tongue', round(K['under'], 2), 'constants', K['g'].round(2).tolist(), 'lip width', {k: v for k, v in K['lw'].items() if abs(np.log(v)) > .15})
