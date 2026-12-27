"""Timing chosen by the controller. No sound has a duration written in.

The controller plans the commands of a sentence and how long each sound lasts together, by making one cost small:
  not being understood:  LAM * sum over sounds of  s * -log(p),  p = 1 - .99 exp(-E / TAU), the chance that the sound is recognized,
                         E = time during which the sound's target is met (match, 0 to 1, summed over time),
  missing the target:    the same distance from the target region as in practice (control/speak.py), weighted by s,
  effort:                muscle activity and its change over time,
  time:                  CT per second of speech, FINAL times as much in the last syllable of a phrase.
s (precision) is 1 in stressed syllables of content words and WEAK elsewhere. Prosody enters only through s and FINAL.
Muscles, jaw, lips, velum, and glottis answer their commands with their own lags, so a sound takes as long as it takes to get to its target and stay there. Commands may start before the sound does.
The form (understanding or parsing, effort, and duration weighed against each other) follows Simko and Cummins (2011); timing outside the units of phonology follows the argument of Turk and Shattuck-Hufnagel (2020)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from control.speak import *; import control.speak as CS, os
WT = dict(TAU=.035, LAM=3., CT=40., WEAK=.6, FINAL=.12, MISS=.3, EFF=.5, KAP=2.5); LAG = dict(lips=.018, velum=.030, glottis=.016); FLOOR_ = .010; MAXP = 40; NTIME = int(os.environ.get('NTIME', 600));         # lags of a critically damped answer, s, assumed; KAP in WT: distance (in units of the target's tolerance) at which the match falls to 1/e
def layout(words):
    """The list of targets of a sentence: name, precision, whether in the last syllable, and the sound it belongs to."""
    o = []; last = len(words) - 1
    for i, (ph, st, content) in enumerate(words):
        vi = [j for j, x in enumerate(ph) if x in VOW]; F_ = sum([[(x, k) for x in ((q[0] for q in PARTS[p]) if p in PARTS else (p,))] for k, p in enumerate(ph)], [])
        syl = lambda k: max([n for n, v in enumerate(vi) if n == 0 or k > vi[n - 1] + (1 if v - vi[n - 1] > 2 else 0)], default=0)          # a single consonant between vowels goes with the later vowel
        for x, k in F_:
            strong = content and st is not None and syl(k) == vi.index(st); nx = ph[k + 1] if k + 1 < len(ph) else (words[i + 1][0][0] if i < last else '#'); pv = ph[k - 1] if k else (words[i - 1][0][-1] if i else '#'); o.append(dict(n=x, s=1. if strong else None, final=i == last and syl(k) == len(vi) - 1, word=i, k=k, p=ph[k], stress=k == st and content))
            if ph[k] in 'ptk' and pv != 's' and strong and k < st and (nx in VOW or nx in 'wlj'): o.append(dict(n=ph[k] + '+', s=1., final=i == last and syl(k) == len(vi) - 1, word=i, k=k, p=ph[k] + '+', air=True))          # only a stop before a stressed vowel asks for breath after it; how long it lasts is not given
    return o
def tables(L, T_):
    """Numbers for the optimizer, padded to one length so that it is compiled once."""
    m = len(L); Z = lambda *s: np.zeros((MAXP,) + s); F, hF, som, wS, lip, wL, lh, gl, wg, ve, wv, s0, sw, fin, rn, on, rel, evid = Z(3), Z(), Z(6), Z(6), Z(2), Z(2), Z(), Z(), Z(), Z(), Z(), Z(), Z(), Z(), Z(), Z(), Z(), Z()
    for k, q in enumerate(L):
        x = q['n']; p = x.rstrip('+'); on[k] = 1; s0[k] = 1. if q['s'] else 0.; sw[k] = 0. if q['s'] else 1.; fin[k] = q['final']; near = next((T_[r['n']] for r in L[k + 1:] + L[:k][::-1] if r['p'].rstrip('+') in VOW), T_['ə']); t = T_[p] if p in T_ else near; som[k] = t['som']; lip[k] = t['lips']; lh[k] = t['lh']; gl[k], wg[k] = .045, 1 / .02; ve[k], wv[k] = 0., .5; evid[k] = .5 if x in TWO else 1.          # the two parts of a diphthong share the precision of one sound
        if x.endswith('+'):
            rel[k] = 1.; wL[k] = 0.; gl[k], wg[k] = (.27, 1 / .06) if q.get('air') else (.045, 0.); evid[k] = 1. if q.get('air') else 0.; wv[k] = 4.; continue
        if t['F'] is not None and p in T_ and p != 'h': F[k] = t['F']; hF[k] = 1.
        if p in TIP: wS[k] = [1 / .05, 1 / .10, TIPW / .15, TIPW / 1., TIPW / .3, TIPW / 3.]; wL[k] = [.3, .5]; som[k, 0] = {'s': .08, 'z': .08, 'ʃ': .1, 'ð': .08}.get(p, .0)
        elif p in 'kg': wS[k] = [0, 0, 1 / .05, 1 / .8, 1 / .5, 0]; wL[k] = [.3, .5]; som[k, 2] = .0
        elif p in 'pbv': wL[k] = [8., 1.]; lip[k, 0] = .02 if p != 'v' else .1
        elif p == 'h': wL[k] = [.5, .5]
        else: wS[k] = np.array([1, 1, 1, .5, 1, .2]) / .45; wL[k] = [4., 3.]
        if p == 'ʃ': wL[k] = [2., 4.]
        if p == 'w': wS[k] = 0; lip[k] = [.42, .2]; wL[k] = [8., 4.]
        if p in ('u', 'oʊ2', 'ɚ', 'ʊ'): wL[k] = [6., 4.]
        if p in ('ɚ', 'ʃ'): rn[k] = 2. if p == 'ʃ' else 1.
        if p in ('s', 'ʃ'): gl[k], wg[k] = .25, 1 / .06
        if p == 'h': gl[k], wg[k] = .20, 1 / .05
        if p in 'ptk': wg[k] = 0.          # the glottis is free during the closure; what it needs at the release is the release's own target
        if p == 'z': gl[k] = .06
        if p == 'v': gl[k] = .065
        if p == 'n': ve[k], wv[k] = .5, 8.
        if p.rstrip('+') in STOP | {'s', 'z', 'ʃ', 'v'}: wv[k] = 25.
    return dict(F=F, hF=hF, som=som, wS=wS, lip=lip, wL=wL, lh=lh, gl=gl, wg=wg, ve=ve, wv=wv, s0=s0, sw=sw, fin=fin, rn=rn, on=on, rel=rel, ev=evid)
def follow(u, tau, x0):
    """Critically damped answer to a command."""
    def f(s, a): x, v = s; v = (v + DT * (a - x) / tau ** 2) / (1 + 2 * DT / tau + DT ** 2 / tau ** 2); x = x + DT * v; return (x, v), x
    return jax.lax.scan(f, (x0, jnp.zeros_like(x0)), u)[1]
START = .15; hub = lambda r: jnp.sqrt(1 + r ** 2) - 1; TT = jnp.arange(NTIME) * DT; G0 = [None]
def shape_(q, B, W):
    """From the free numbers to durations, commands, and the answers of the plant. Commands: one value at the start and one in the middle of each sound, shifted earlier by a lead that is free too."""
    d = (FLOOR_ + jax.nn.softplus(q['d']) * .1) * B['on']; b = START + jnp.concatenate([jnp.zeros(1), jnp.cumsum(d)]); a, e = b[:-1], b[1:]; lead = .12 * jax.nn.sigmoid(q['lead']); tk = jnp.stack([a, .5 * (a + e)], 1).reshape(-1) - jnp.repeat(lead, 2); tk = jax.lax.cummax(tk) + jnp.arange(2 * MAXP) * 1e-5; it = lambda v: jax.vmap(lambda c: jnp.interp(TT, tk, c), 1, 1)(v)
    V = it(dec(q['P'].reshape(2 * MAXP, -1))); Lc = it(q['L'].reshape(2 * MAXP, 2)); gv = it(q['G'].reshape(2 * MAXP, 2)); g0 = B['g0']; z, j = play(V, V[0, :NA], g0); lips = follow(Lc, LAG['lips'], Lc[0]); lips = jnp.stack([jnp.maximum(lips[:, 0], .02), lips[:, 1]], 1); gl = follow(.02 + .38 * jax.nn.sigmoid(gv[:, 0]), LAG['glottis'], jnp.array(.2)); ve = follow(.6 * jax.nn.sigmoid(gv[:, 1]), LAG['velum'], jnp.array(0.)); lh = jnp.interp(TT, .5 * (a + e) + 1e-5 * jnp.arange(MAXP), B['lh']); return dict(d=d, a=a, e=e, V=V, z=z, j=j, lips=lips, gl=gl, ve=ve, lh=lh, Lc=Lc, lead=lead)
def feel_(z, j, l, h, r, sb, G):
    P_ = surface(z)[:NT]; s = senses(P_, jaw(j), l, h)[3:9]; (A, L), _ = tract(P_, jaw(j), h, l); A = extra(A, 0., jnp.where(r > 1.5, CS.UNDER, jnp.minimum(r, 1.) * 4 * jax.nn.sigmoid(sb)), G) - .006; A = .22 + .05 * jax.nn.softplus((A - .22) / .05); return jnp.concatenate([jnp.log(formants_from_area(A, L)), s])
ST2 = slice(None, None, 2)
def cost(q, B, W, full=False):
    X = shape_(q, B, W); a, e = X['a'], X['e']; t = TT[ST2]; within = jax.nn.sigmoid((t[:, None] - a) / .003) * jax.nn.sigmoid((e - t[:, None]) / .003) * B['on']; r = (within * B['rn']).sum(1); S = jax.vmap(lambda z, j, l, h, r: feel_(z, j, l, h, r, q['sb'], B['G']))(X['z'][ST2], X['j'][ST2], X['lips'][ST2], X['lh'][ST2], r)
    eF = hub((S[:, None, :3] - B['F']) / TF).sum(-1) * B['hF']; eS = hub((S[:, None, 3:] - B['som']) * B['wS']).sum(-1); eL = hub((X['lips'][ST2][:, None] - B['lip']) * B['wL']).sum(-1); eG = hub((X['gl'][ST2][:, None] - B['gl']) * B['wg']); eV = hub((X['ve'][ST2][:, None] - B['ve']) * B['wv']); er = eF + eS + eL + eG + eV; dt = 2 * DT
    match = jnp.exp(-er / W['KAP']); E = (match * within).sum(0) * dt; s = B['s0'] + B['sw'] * W['WEAK']; miss = (er * within).sum(0) / jnp.maximum(within.sum(0), 1e-3)
    dur = X['d'] * (1 - B['fin'] * (1 - W['FINAL'])); end = e[-1]; live = jax.nn.sigmoid((end + .1 - TT) / .02); eff = 6. * ((X['V'][:, :NA] ** 2).sum(1) * live).sum() * DT + .012 * (jnp.diff(X['V'], axis=0) ** 2).sum() / DT + .004 * (jnp.diff(X['Lc'], axis=0) ** 2).sum() / DT + .02 * (jnp.diff(X['gl']) ** 2).sum() / DT * 4
    J = dict(unheard=W['LAM'] * (B['ev'] * B['on'] * s * -jnp.log(1 - .99 * jnp.exp(-E / W['TAU']))).sum(), miss=.35 * W['MISS'] * (B['on'] * jnp.where(B['ev'] == .5, .5, 1.) * s * miss).sum(), effort=W['EFF'] * eff, time=W['CT'] * dur.sum()); tot = sum(J.values()) + .02 * jnp.square(q['P'][:, 0] - q['P'][:, 1]).sum(); return (tot, (J, X, E, miss, S)) if full else tot
from functools import partial
@partial(jax.jit, static_argnums=(3, 4))
def solve(q0, B, W, n=400, lr=.05): return adam(lambda q: cost(q, B, W), q0, n, lr)
def first_guess(L, T_, U0):
    to = lambda U: np.r_[np.log(np.clip(U[:NA], .01, .95) / (1 - np.clip(U[:NA], .01, .95))), np.arctanh(np.clip(U[NA:] / 3, -.95, .95))]; P = np.zeros((MAXP, 2, NA + 4)); Lp = np.zeros((MAXP, 2, 2)); G = np.zeros((MAXP, 2, 2)); inv = lambda y, lo, hi: np.log((y - lo) / (hi - y)); B = tables(L, T_); u = to(U0('ə'))
    for k in range(MAXP):
        if k < len(L):
            n = L[k]['n'].rstrip('+')
            if not L[k]['n'].endswith('+') and n != 'h': u = to(U0(n))
            elif k + 1 < len(L): u = to(U0(L[k + 1]['n'].rstrip('+')))
        P[k] = u; Lp[k] = B['lip'][min(k, len(L) - 1)]; G[k, :, 0] = inv(np.clip(B['gl'][k] if k < len(L) else .2, .025, .39), .02, .40); G[k, :, 1] = inv(np.clip(B['ve'][k], .01, .55), 0, .6)
    return dict(P=f4(P), L=f4(Lp), G=f4(G), d=f4(np.full(MAXP, .35)), lead=f4(np.full(MAXP, -.5)), sb=f4(0.)), {k: f4(v) for k, v in B.items()}          # every sound starts out equally long
def plan(words, T_, U0, g, W=None, q0=None, n=400, lr=.05, corr=None):
    """The controller's plan: segments with the durations it chose, and the movements."""
    W = {**WT, **(W or {})}; L = layout(words); q, B = first_guess(L, T_, U0); q = q0 or q; B['F'] = B['F'] + (0. if corr is None else f4(np.pad(corr, ((0, MAXP - len(corr)), (0, 0))))); B.update(G=f4(g), g0=f4(np.asarray(U0('ə'))[NA:])); W_ = {k: f4(v) for k, v in W.items()}; q = q if q0 is not None or W['CT'] <= 15 else solve(q, B, {**W_, 'CT': f4(12.)}, 250, .05)[0]; q, h = solve(q, B, W_, n if q0 is not None or W['CT'] <= 15 else 180, lr if q0 is not None or W['CT'] <= 15 else .03);          # first an unhurried plan, then at the wanted pace
    _, (J, X, E, miss, S) = jax.jit(lambda q: cost(q, B, W_, True))(q); d = np.array(X['d']); a = np.array(X['a']); e = np.array(X['e']); seg = []; acc = []
    for k, x in enumerate(L):          # two parts of a diphthong are one sound again
        if k and x['n'].endswith('2') and L[k - 1]['n'].endswith('1'): seg[-1] = (seg[-1][0], seg[-1][1], float(e[k])); continue
        seg.append((x['p'], float(a[k]), float(e[k])))
    seg0 = list(seg)
    for (p, x, y), l in zip(seg0, [q_ for k, q_ in enumerate(L) if not (k and q_['n'].endswith('2') and L[k - 1]['n'].endswith('1'))]):
        if l.get('stress') and p in VOW: acc.append((x, y))
    if seg[-1][0] in STOP: seg.append((seg[-1][0] + '+', seg[-1][2], seg[-1][2] + .03))          # the last stop is let go
    T = int(np.ceil((seg[-1][2] + .25) / DT / 50) * 50); T = min(T, NTIME); (A, Ls), _ = jax.jit(jax.vmap(lambda z, j, l, h: tract(surface(z)[:NT], jaw(j), h, l)))(X['z'][:T], X['j'][:T], X['lips'][:T], X['lh'][:T]); t = np.arange(T) * DT; ur = f4(sum((((t >= x) & (t < y)) * (2. if p == 'ʃ' else 1.) for p, x, y in seg if p in ('ɚ', 'ʃ')), np.zeros(T))); A = jax.vmap(lambda a, r: extra(a, 0., jnp.where(r > 1.5, CS.UNDER, jnp.minimum(r, 1.) * 4 * jax.nn.sigmoid(q['sb'])), B['G']))(A, ur)
    return dict(q=q, seg=seg, acc=acc, L_=L, spans=[(float(x), float(y)) for x, y in zip(a[:len(L)], e[:len(L)])], A=np.array(A), L=np.array(Ls), z=np.array(X['z'][:T]), j=np.array(X['j'][:T]), V=np.array(X['V'][:T]), lips=np.array(X['lips'][:T]), lh=np.array(X['lh'][:T]), gl=np.array(X['gl'][:T]), ve=np.array(X['ve'][:T]), lead=np.array(X['lead'])[:len(L)], E=np.array(E)[:len(L)], miss=np.array(miss)[:len(L)], J={k: float(v) for k, v in J.items()}, h=np.array(h), T=T)
def speak_plan(K, g, f0=None, rounds=3):
    """Sound of a plan: its own glottis and velum, pitch by the accents, breathing as before."""
    f0 = pitch(K['seg'], K['acc'], K['T']) if f0 is None else f0; old = CS.velum; ga = np.maximum(K['gl'], .02); ga = np.where(np.abs(ga - .045) < .012, .045, ga); t = np.arange(K['T']) * DT; ga = np.where((t < K['seg'][0][1] - .015) | (t > K['seg'][-1][2]), .2, ga); vv = np.where(K['ve'] < .06, 0., K['ve'])
    CS.velum = lambda seg, T, top=.5: vv[:T]
    try: y, o = voice_it(K, K['seg'], K['acc'], K['T'], f0, g, rounds=rounds, ga=ndimage.gaussian_filter1d(ga, .8))
    finally: CS.velum = old
    return finish(y), dict(o, raw=y)
def say_chosen(words, T_, U0, g, W=None, trials=1, log=print):
    """Plan, speak, hear, and plan again with what was heard, as in control/speak.py, with the durations free each time."""
    K = plan(words, T_, U0, g, W); y, o = speak_plan(K, g); m = len(K['L_']); goal = np.array([T_[x['n']]['F'] if x['n'] in T_ and T_[x['n']]['F'] is not None and x['n'] != 'h' else np.full(3, np.nan) for x in K['L_']]); corr = np.zeros((m, 3)); err = []; raw = o.pop('raw')
    for r in range(trials + 1):
        e = hear(raw, [(x['n'], a, b) for x, (a, b) in zip(K['L_'], K['spans'])]) - goal; w = ~np.isnan(e); err.append((100 * np.nanmedian(abs(np.expm1(e)), 0)).round(1).tolist()); log('trial', r, err[-1])
        if r == trials: break
        corr = np.clip(corr - .7 * np.where(w, np.clip(e, -.2, .2), 0) * np.array([1, 1, .5]), -.25, .25); K = plan(words, T_, U0, g, W, q0=K['q'], n=150, lr=.03, corr=corr); y, o = speak_plan(K, g); raw = o.pop('raw')
    return y, K, dict(o, err=err)
