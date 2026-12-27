"""Target regions per phoneme for the deformable tongue, as in DIVA: ranges in formants, in place and degree of the constrictions, and in contact, learned
from the tokens of the single items. Commands (12 activations, four numbers for jaw and hyoid) are not stored. They are found for each sound as the
smallest change from the command before that brings the tongue into the region, or for the whole utterance at once.

What is compared, on the same segments, timing, and distance measure as film/shared_tongue.py: constant commands per phoneme, regions, the middles of the
regions as points, regions in formants only or in constrictions only, and planning ahead. Lips and larynx height come from the film in every version.
regions.py items KAPPA LAM | sentences | report"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.shared_tongue import *; from film import airway_fit as AF; from vt.airway import tract; from vt.acoustics import formants_from_area; from film.tongue_net import XSPLIT
FN = ['F1', 'F2', 'F3', 'front degree', 'front place', 'body degree', 'body place', 'pharynx degree', 'pharynx place', 'front contact', 'body contact']; NF_ = len(FN); AUD, SOM = np.arange(3), np.arange(3, 11)
TOLF = f4([.03, .03, .05, .05, .15, .05, .15, .05, .4, .3, .3])          # one unit of error; also the least half-width of a region
_u = U_; _A = np.c_[np.ones(len(_u)), ((XF - X0) @ JV.T / JS)[_u]]; JB = np.linalg.lstsq(_A, AF.YF[_u, 0], rcond=None)[0]; jaw = lambda j: JB[0] + j @ f4(JB[1:])
CC = set('tdnkgszʃpb'); FRONT, BODY = set('tdn'), set('kg'); TOUCH = (jnp.log1p(1.), jnp.log1p(4.))          # contact force of a closure, 1 to 4 kPa cm. The contour doesn't show it: assumed, from tongue-palate pressures of a few kPa over about 1 cm
def touch(a, j):
    h = (jnp.concatenate([a, f4(X0) + (j * f4(JS)) @ f4(JV)]) - NET['mu']) / NET['s']
    for i in range(NL - 1): h = jnp.tanh(h @ NET[f'PW{i}'] + NET[f'Pb{i}'])
    return h @ NET[f'PW{NL - 1}'] + NET[f'Pb{NL - 1}']
def soft(d, x, k): w = jax.nn.softmax(-d / k); return (w * d).sum(), (w * x).sum()
def senses(P, ja, lips, lh):
    """Formants (log), degree and place of the constriction in front, at the body, and in the pharynx, cm, for a tongue surface P (root to tip)."""
    (A, L), w = tract(P, ja, lh, lips); u = jnp.linspace(0, len(P) - 1, 90); i = jnp.clip(u.astype(int), 0, len(P) - 2); f = (u - i)[:, None]; Q_ = P[i] * (1 - f) + P[i + 1] * f; q, _, _ = nearest(Q_, ROOF); d = jnp.sqrt(((q - Q_) ** 2).sum(1) + 1e-6); fr = jax.nn.sigmoid((Q_[:, 0] - XSPLIT) / .08); far = 3.
    yp = jnp.arange(N_PH) / N_PH; return jnp.concatenate([jnp.log(formants_from_area(A, L)), jnp.stack([*soft(d + far * (1 - fr), Q_[:, 0], .04), *soft(d + far * fr, Q_[:, 0], .04), *soft(w[:N_PH], 7 * yp, .06)])])
def out_of(u, lips, lh): a, j = u[:NA], u[NA:]; return jnp.concatenate([senses(surface(rest(a, j))[:NT], jaw(j), lips, lh), touch(a, j)])
from vt.geometry import N_PH
def extras(t, lag):
    """Lips (opening, protrusion) and larynx height of the film at sound times t."""
    k = np.clip(np.interp(t - lag, AF.T_, np.arange(len(AF.T_))), 0, len(AF.T_) - 1); f = lambda v: np.interp(k, np.arange(len(v)), v); return np.stack([np.maximum(f(AF.g), .02), f(AF.fr) - AF.FR0], 1), f(AF.LHF)
def tokens(C, known):
    """For each token of the items: phoneme, and the mean of its senses over the frames of its middle, from the traced contour. Contact can't be seen."""
    R = []; s1 = jax.jit(jax.vmap(senses))
    for n, (c, l) in enumerate(C):
        for p, a, b in phones(c['seg'], known):
            t = np.linspace(a + .4 * (b - a), a + .8 * (b - a), 5); k = np.unique(np.round((t - l) * FPS).astype(int) - 48); e, h = extras((k + 48) / FPS + l, l); R.append((n, p, np.median(np.array(s1(f4(cm(LINE[k])[:, :40]), f4(AF.YF[k, 0]), f4(e), f4(h))), 0), b - a))
    return R
def regions(R, known, kappa, leave=()):
    """Middle and half-width per phoneme. The spread of a phoneme with few tokens is drawn toward that of its class (consonants or vowels) with the weight of two tokens."""
    R = [r for r in R if r[0] not in leave]; cls = lambda p: p in CC; dev = {True: [], False: []}; M_, S_ = {}, {}
    for p in known: v = np.array([r[2] for r in R if r[1] == p]); M_[p] = v.mean(0); dev[cls(p)] += list((v - v.mean(0)) * (len(v) / max(len(v) - 1, 1)) ** .5) if len(v) > 1 else []; S_[p] = (((v - v.mean(0)) ** 2).sum(0), len(v))
    pool = {q: np.mean(np.square(dev[q]), 0) for q in dev}; mid, half, dur = np.zeros((len(known), NF_)), np.full((len(known), NF_), 99.), np.zeros(len(known))
    for i, p in enumerate(known):
        ss, n = S_[p]; s = np.sqrt((ss + 2 * pool[cls(p)]) / (max(n - 1, 0) + 2)); mid[i, :9] = M_[p]; half[i, :9] = np.maximum(kappa * s, np.array(TOLF)[:9]); dur[i] = np.median([r[3] for r in R if r[1] == p])
        if cls(p): half[i, :3] = 99.          # no formants in closures and frication
        for q, c in ((FRONT, 9), (BODY, 10)):
            if p in q: mid[i, c] = (TOUCH[0] + TOUCH[1]) / 2; half[i, c] = (TOUCH[1] - TOUCH[0]) / 2; mid[i, 3 if c == 9 else 5], half[i, 3 if c == 9 else 5] = 0., .06          # the constriction is a contact
    return f4(mid), f4(half), dur
WU = f4(np.r_[np.full(NA, 1 / .12), np.full(4, 1.)]); squash = lambda q: jnp.concatenate([jnp.clip(q[..., :NA], 0., 1.), jnp.clip(q[..., NA:], -3., 3.)], -1)
ZC = NET['zs'] / (27 ** .5 * .3)          # one unit of change of the surface: 3 mm on average
def change(u, p, met):
    """Distance between two commands: of activations and jaw (met 0), or mostly of the tongue surface that they give (met 1)."""
    return jnp.concatenate([(1. - .8 * met) * WU * (u - p), met * ZC * (rest(u[:NA], u[NA:]) - rest(squash(p)[:NA], squash(p)[NA:]))])
def residual(u, prev, nxt, mid, half, use, lips, lh, lam, wt, met=0.):
    """Violation of the region, change from the neighboring commands, effort."""
    s = out_of(squash(u), lips, lh); d = s - mid; v = jnp.sign(d) * jax.nn.relu(jnp.abs(d) - half) / TOLF * use; v = v / jnp.sqrt(1 + (v / 6) ** 2); r = [jnp.sqrt(wt) * v, jnp.sqrt(lam) * change(u, prev, met), jnp.sqrt(.02) * WU[:NA] * u[:NA], 30. * (u - squash(u))]; return jnp.concatenate(r + ([] if nxt is None else [jnp.sqrt(lam) * change(u, nxt, met)]))
def lm(res, u, n=16):
    """Levenberg-Marquardt with four sizes of damping per step."""
    def it(c, _):
        u, l = c; r = res(u); J = jax.jacfwd(res)(u); H, g = J.T @ J, J.T @ r; L = l * jnp.array([.05, 1., 20., 400.]); D = jax.vmap(lambda q: -jnp.linalg.solve(H + q * jnp.diag(WU ** 2) + 1e-9 * jnp.eye(len(u)), g))(L); c_ = jax.vmap(lambda d: (res(u + d) ** 2).sum())(D); i = jnp.nan_to_num(c_, nan=1e12).argmin(); ok = c_[i] < (r ** 2).sum(); return (jnp.where(ok, u + D[i], u), jnp.clip(jnp.where(ok, L[i], l * 50), 1e-3, 1e5)), None
    return squash(jax.lax.scan(it, (u, 1.), None, length=n)[0][0])
STARTS = f4(np.stack([np.r_[np.full(NA, .05), np.zeros(4)], np.r_[.3, 0, .1, 0, 0, .05, 0, .15, 0, .1, 0, .2, 0, 0, 0, 0], np.r_[.05, 0, .05, .1, .15, 0, .2, 0, 0, .3, 0, 0, 0, 0, 0, 0]]))          # rest, body up and forward, blade up
@jax.jit
def carry(u0, mid, half, use, lips, lh, lam, wt, live, met):
    """Commands one after the other, each from the one before. The search starts from the command before and from three other postures, and the best end counts."""
    def f(p, x):
        m_, h_, l_, y_, w_, on = x; res = lambda u: residual(u, p, None, m_, h_, use, l_, y_, lam, w_, met); S = jnp.stack([p] + [squash(p * .5 + .5 * q) for q in STARTS]); V = jax.vmap(lambda q: lm(res, q))(S); u = V[jnp.nan_to_num(jax.vmap(lambda u: (res(u) ** 2).sum())(V), nan=1e12).argmin()]; u = jnp.where(on, u, p); return u, u
    return jax.lax.scan(f, u0, (mid, half, lips, lh, wt, live))[1]
@jax.jit
def plan(u0, U, mid, half, use, lips, lh, lam, wt, live, met):
    """All commands of the utterance together: sweeps over odd and even sounds, each between its neighbors."""
    n = len(U); odd = jnp.arange(n) % 2
    def sweep(U, k):
        P = jnp.concatenate([u0[None], U[:-1]]); N = jnp.concatenate([U[1:], U[-1:]]); last = jnp.concatenate([~live[1:], jnp.array([True])]); V = jax.vmap(lambda u, p, x, z, m_, h_, l_, y_, w_: lm(lambda q: residual(q, p, jnp.where(z, q, x), m_, h_, use, l_, y_, lam, w_, met), u, 5))(U, P, N, last, mid, half, lips, lh, wt); return jnp.where(((odd == k % 2) & live)[:, None], V, U), None
    return jax.lax.scan(sweep, U, jnp.arange(24))[0]
def script(c, lag, known, n):
    """Sounds of an utterance with their regions' numbers, durations, and the film's lips and larynx in their middle."""
    q = phones(c['seg'], known); m_ = len(q); t = np.array([(a + b) / 2 for _, a, b in q]); e, h = extras(t, lag); pad = lambda v: np.concatenate([v, np.repeat(v[-1:], n - m_, 0)]); return dict(i=pad(np.array([known.index(p) for p, _, _ in q])), lips=f4(pad(e)), lh=f4(pad(h)), dur=pad(np.array([b - a for _, a, b in q])), live=jnp.arange(n) < m_)
KINDS = {'regions': (np.ones(NF_), 1., 'carry'), 'regions, planned ahead': (np.ones(NF_), 1., 'plan'), 'points': (np.ones(NF_), 0., 'carry'), 'points, planned ahead': (np.ones(NF_), 0., 'plan'), 'formant regions for vowels': (None, 1., 'carry'), 'constriction regions': (np.r_[np.zeros(3), np.ones(8)], 1., 'carry'), 'regions, planned ahead, smallest movement of the surface': (np.ones(NF_), 1., 'plan', 1.)}
def commands(kind, s, M3, lam, reduce=False):
    mid, half, dur = M3; use, k, how, met = (*KINDS[kind], 0.)[:4]; i = s['i']; m_, h_ = mid[i], jnp.where(half[i] > 50, 99., k * half[i])
    if use is None: vow = ~np.array([half[q, 0] > 50 for q in i]); h_ = h_.at[:, 3:9].set(jnp.where(vow[:, None], 99., h_[:, 3:9])); use = np.ones(NF_)
    wt = f4(np.minimum(s['dur'] / dur[i], 1.) if reduce else np.ones(len(i))); u0 = jnp.concatenate([jnp.full(NA, .02), s['j0']]); U = carry(u0, m_, h_, f4(use), s['lips'], s['lh'], lam, wt, s['live'], met); return plan(u0, U, m_, h_, f4(use), s['lips'], s['lh'], lam, wt, s['live'], met) if how == 'plan' else U
@jax.jit
def produce(U, on, co, tm, g0, T_0): V = gates(on, co, T_0.shape[0], time_of(tm)) @ U; return V, play(V, V[0, :NA], g0)
@jax.jit
def heard(z, j, lips, lh): return jax.vmap(lambda z, j, l, h: senses(surface(z)[:NT], jaw(j), l, h)[:3])(z, j, lips, lh)
def judge(U, c, l, e, on, co, tm):
    """Distance to the traced surface, closures, and formants against the recording, for the commands of one utterance."""
    V, (z, j) = produce(U, on, co, tm, f4(e['j'][0]), jnp.zeros(len(c['y']))); r = measure(np.array(z), None, e, c); t = c['t0'] + np.arange(len(c['y'])) * DT; x, h = extras(t, l); F = np.array(heard(z, j, f4(x), f4(h))); w = c['wF'] > 0; r['F'] = (100 * abs(np.expm1(F - c['F']))[w]).round(1).tolist(); r['Ft'] = t[w].round(3).tolist(); return r, np.array(z), np.array(V), np.array(j)
def inside(s, M3, U0, d, on, co, tm, T, n=400, free=False, effort=3.):
    """Best case for the regions: a command for every sound, fitted to the film, with a high cost for leaving the region, or without regions (free). The cost of effort keeps the highest
    activation of a frame near 15%, as in the fits of single frames; without it these fits ask for 40 to 85%."""
    mid, half, _ = M3; half = jnp.full_like(half, 99.) if free else half; m_, h_ = mid[s['i']], half[s['i']]; g0 = d['j'][0]; Z_ = jnp.zeros(T); to = lambda U: jnp.concatenate([jnp.log(jnp.clip(U[:, :NA], .01, .95) / (1 - jnp.clip(U[:, :NA], .01, .95))), jnp.arctanh(jnp.clip(U[:, NA:] / 3, -.95, .95))], 1)
    def cost(q): U = dec(q['P']); V = gates(on, co, T, time_of(tm)) @ U; z, j = play(V, V[0, :NA], g0); S = jax.vmap(out_of)(U, s['lips'], s['lh']); v = jax.nn.relu(jnp.abs(S - m_) - h_) / TOLF; return fit_error(z, j, d, V) + effort * (V[:, :NA] ** 2).sum(1).mean() + .3 * (jnp.sqrt(1 + v ** 2) - 1).sum(1) @ s['live'] / s['live'].sum()
    q, _ = jax.jit(lambda q: adam(cost, q, n, .04))(dict(P=to(U0))); return dec(q['P'])
def setup(f=NF):
    L = pickle.load(open(f'{DATA}/shared_fe_{f}.pkl', 'rb')); C = lagged(); known = L['known']; idx = {p: i for i, p in enumerate(known)}; return L, C, known, idx
mean_ = lambda R: round(float(np.mean([r['mm'] for r in R])), 2); fmt = lambda R: np.median(np.concatenate([np.reshape(r['F'], (-1, 3)) for r in R]), 0).round(1).tolist()
def item_test(kappa, lam, kinds, out):
    C = lagged(); I = [c for c, _ in C]; E = [film_case(c, l) for c, l in C]; res = {}
    for f in range(NF):
        L, _, known, idx = setup(f); J, ON, CO = pack(I, known, idx); n = J.shape[1]; R = tokens(C, known); M3 = regions(R, known, kappa, leave=L['out'])
        for i in L['out']:
            s = dict(script(*C[i], known, n), j0=f4(E[i]['j'][0])); res.setdefault('constant commands', []).append(judge(dec(jnp.array(L['P']))[J[i]], *C[i], E[i], ON[i], CO[i], jnp.array(L['tm']))[0])
            for k in kinds: res.setdefault(k, []).append(judge(commands(k, s, M3, lam), *C[i], E[i], ON[i], CO[i], jnp.array(L['tm']))[0])
    o = {k: dict(mm=mean_(v), F=fmt(v), closed=[round(float(np.mean([g < t for r in v for _, g in r['closures']])), 2) for t in (.5, 1.)]) for k, v in res.items()}; print(kappa, lam, o, flush=True); json.dump(o, open(out, 'w'))
if __name__ == '__main__' and sys.argv[1] == 'items': item_test(float(sys.argv[2]), float(sys.argv[3]), sys.argv[5].split(';') if len(sys.argv) > 5 else ['regions'], sys.argv[4])
def sentence_test(si, kappa, lam):
    """The two sentences from what the items taught: the segments' times, first posture, lips, and larynx height are those of the film."""
    L, C, known, idx = setup(); R = tokens(C, known); M3 = regions(R, known, kappa); lag = LAGS[si]; c = case([s for s in SEG[si]], lag, f'sentence {si + 1}'); e = film_case(c, lag, 130); J, ON, CO = pack([c], known, idx); on, co, tm = ON[0], CO[0], jnp.array(L['tm']); s = dict(script(c, lag, known, len(J[0])), j0=f4(e['j'][0])); q = phones(c['seg'], known); out = {}; keep = {}
    old = pickle.load(open(f'{DATA}/shared_fe_sentence{si}.pkl', 'rb'))['out']; runs = {'constant commands': lambda: dec(jnp.array(L['P']))[J[0]]}
    for k in KINDS: runs[k] = lambda k=k: commands(k, s, M3, lam)
    runs['nearest to the film inside the regions'] = lambda: inside(s, M3, jnp.array(commands('regions, planned ahead', s, M3, lam)), {k: v[0] for k, v in pile([e]).items()}, on, co, tm, len(c['y']))
    runs['nearest to the film without regions'] = lambda: inside(s, M3, jnp.array(commands('regions, planned ahead', s, M3, lam)), {k: v[0] for k, v in pile([e]).items()}, on, co, tm, len(c['y']), free=True)
    for k in ('regions', 'regions, planned ahead', 'points, planned ahead'): runs[k + ', cost of a miss grows with time'] = lambda k=k: commands(k, s, M3, lam, True)
    f_ms = np.array([np.nan] * 0); t_f = c['t0'] + e['i'][:int(e['w'].sum())] * DT; cls = np.array(['none'] * len(t_f), object); seg_of = np.full(len(t_f), -1)
    for n, (p, a, b) in enumerate(c['seg']): m_ = (t_f >= a) & (t_f < b); z = SAME.get(p.rstrip('+'), p.rstrip('+')); cls[m_] = ('vowel' if z not in CC else 'consonant') if z in known else 'not learned'; seg_of[m_] = n
    def add(nm, r, z, V, j): pf = np.array(r['per_frame']); F = np.reshape(r['F'], (-1, 3)); out[nm] = dict(mm=r['mm'], highest_activation_percent=(100 * np.percentile(np.asarray(V)[:, :NA].max(1), [50, 90, 100])).round(0).tolist(), by_kind={g: round(float(pf[cls == g].mean()), 2) for g in ('vowel', 'consonant', 'not learned')}, F=np.median(F, 0).round(1).tolist(), closures=r['closures'], per_vowel=[(p, round(b - a, 3), round(float(pf[seg_of == n].mean()), 2)) for n, (p, a, b) in enumerate(c['seg']) if p in known and p not in CC and (seg_of == n).any()]); keep[nm] = dict(z=z, V=V, j=j); print(si + 1, nm, out[nm]['mm'], out[nm]['by_kind'], out[nm]['F'], 'closed <1 mm', sum(g < 1 for _, g in r['closures']), 'of', len(r['closures']), flush=True)
    for nm, f in runs.items(): add(nm, *judge(f(), c, lag, e, on, co, tm))
    for nm in ('commands fitted, one per phoneme', 'a command for every segment'):
        o = old[nm]; t = c['t0'] + np.arange(len(c['y'])) * DT; x, h = extras(t, lag); U, z = o['U'], o['z']; g0 = f4(e['j'][0]); z2, j = jax.jit(lambda U: play(U, U[0, :NA], g0))(jnp.array(U)); F = np.array(heard(z2, j, f4(x), f4(h))); w = c['wF'] > 0; r = dict(measure(np.array(z2), None, e, c), F=(100 * abs(np.expm1(F - c['F']))[w]).tolist()); add(nm + ' (from the film)', r, np.array(z2), U, np.array(j))
    pickle.dump(dict(case=c, e=e, out=out, keep=keep, known=known, M3=M3, kappa=kappa, lam=lam), open(f'{DATA}/regions_sentence{si}_{kappa}_{lam}.pkl', 'wb'))
if __name__ == '__main__' and sys.argv[1] == 'sentence': sentence_test(int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]))
def report():
    out = {}; L, C, known, idx = setup(); mid, half, _ = regions(tokens(C, known), known, 1.); out['numbers per version'] = dict(constant_commands=len(known) * (NA + 4), regions=int(2 * (np.array(half) < 50).sum()), sounds=len(known), measured_not_fitted='regions: means and spreads over tokens, spreads partly pooled; no value of a region was adjusted to a contour')
    out['items left out'] = json.load(open(f'{DATA}/regions_items.json'))
    for si in (0, 1):
        for kp in ('1.0', '0.5'):
            D = pickle.load(open(f'{DATA}/regions_sentence{si}_{kp}_0.05.pkl', 'rb')); out[f'sentence {si + 1}, half-width {float(kp):g} sd'] = {k: dict(mm=v['mm'], highest_activation_percent=v['highest_activation_percent'], learned_sounds={g: v['by_kind'][g] for g in ('vowel', 'consonant')}, F=v['F'], closed_under_1mm=f"{sum(g < 1 for _, g in v['closures'])} of {len(v['closures'])}") for k, v in D['out'].items()}
            if kp == '1.0': o = D['out']; out[f'sentence {si + 1}, vowels: duration s, error of regions, with cost growing with time'] = [(a[0], a[1], a[2], b[2]) for a, b in zip(o['regions, planned ahead']['per_vowel'], o['regions, planned ahead, cost of a miss grows with time']['per_vowel'])]
    json.dump(out, open('results/regions.json', 'w'), indent=1, ensure_ascii=False); print(out['numbers per version'], out['sentence 1, vowels: duration s, error of regions, with cost growing with time'])
if __name__ == '__main__' and sys.argv[1] == 'report': report()
