"""Speech that no film or recording shows: from a list of sounds to muscle commands and sound.

The controller has a target per sound (control/learn_targets.py) and practices the sentence against those targets, as DIVA does: it plans the muscle commands of the whole sentence so that the formants, the narrow
places, the lips, and the larynx come to their targets in time with small changes and little effort, says it, hears the formants that came out, and plans again with the error taken into account.
Timing, pitch, pressure, and the opening of the folds follow general rules (after Klatt, 1976 and 1979, values as recalled)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.tongue_fit_sound import *; import film.say as SAY; from film.sentences import lpc_formants
from control.learn_targets import learn, TWO, PARTS
VOW = set('ɑ æ ʌ ə ɛ ɪ i ʊ u ɔ ɚ aɪ oʊ'.split()); TIP = set('t d n s z ʃ ð l'.split()); VLESS = set('p t k s ʃ h'.split()); STOP = set('p t k b d g'.split()); NAR = {'lip': set('pbv')}
# --- timing, pitch ---------------------------------------------------------
INH = dict(i=(155, 60), ɪ=(135, 45), ɛ=(150, 70), æ=(230, 80), ɑ=(240, 100), ʌ=(140, 60), ɔ=(240, 100), ʊ=(160, 60), u=(210, 70), ə=(95, 50), ɚ=(180, 80), aɪ=(250, 150), oʊ=(220, 90), w=(80, 60), l=(80, 45), j=(80, 45), n=(70, 50), s=(110, 65), ʃ=(115, 80), z=(80, 50), v=(65, 45), ð=(50, 35), p=(90, 60), b=(85, 60), t=(80, 55), d=(75, 50), k=(85, 60), g=(80, 60), h=(75, 40))
VOT = dict(p=50, t=60, k=68)
SITE = dict(p=0, b=0, t=1, d=1, k=2, g=2)
def timing(words, rate=1.25):
    """words: (sounds, index of the stressed vowel or None, content word). Returns segments (sound, start, end) and marks of accents."""
    F = [(p, i, k, w) for i, w in enumerate(words) for k, p in enumerate(w[0])]; n = len(F); seg = []; acc = []; t = .12; last = len(words) - 1
    for m, (p, i, k, (ph, st, content)) in enumerate(F):
        prv = F[m - 1][0] if m else '#'; nxt = F[m + 1][0] if m + 1 < n else '#'; nw = m + 1 < n and F[m + 1][1] != i; q, mn = INH[p]; f = 1.; vi = [j for j, x in enumerate(ph) if x in VOW]
        if p in VOW:
            stressed = st == k; f *= 1. if stressed and content else (.85 if stressed else .7)
            if len(vi) > 1: f *= .85
            coda = ph[k + 1] if k + 1 < len(ph) else ''; f *= {**dict.fromkeys('ptk', .75), **dict.fromkeys('bdg', 1.15), **dict.fromkeys('vz', 1.3), 'n': .95, 'l': .95}.get(coda, 1.)
            if i == last and k == vi[-1]: f *= 1.35
        else:
            if (prv not in VOW and prv != '#') or (nxt not in VOW and nxt != '#'): f *= .8
            if vi and k < vi[0] and content: f *= 1.1
            if i == last and k > vi[-1]: f *= 1.3
        d = (max(q * f, mn) if f < 1 else q * f) * rate / 1000
        if p in STOP:
            onset = bool(vi) and k < vi[0]; free = nxt in VOW or nxt in ('#', 'w', 'l', 'j', 'h'); d *= .85; seg.append((p, t, t + d)); t += d
            if p in VOT and free: v = (VOT[p] if onset and content else 28.) * rate / 1000; v = .018 if prv == 's' and k > 0 else (.07 if nxt == '#' else v); seg.append((p + '+', t, t + v)); t += v
            elif nxt in STOP and nw and SITE[nxt] != SITE[p]: seg.append((p + '+', t, t + .02)); t += .02          # a light release between stops at different places, as in clear speech
            elif free and nxt == '#': seg.append((p + '+', t, t + .03)); t += .03
            continue
        seg.append((p, t, t + d)); t += d
        if p in VOW and content and st == k: acc.append((t - d, t))
    return seg, acc
def pitch(seg, acc, T, top=122., end=90.):
    t = np.arange(T) * .005; e = seg[-1][2]; f = np.interp(t, [seg[0][1], e], [top, end]); up = np.zeros(T)
    for n, (a, b) in enumerate(acc): c = a + .5 * (b - a); up = np.maximum(up, (.24 if n < len(acc) - 1 else .18) * np.exp(-((t - c) / .075) ** 2 / 2))
    lv = next((b for p, a, b in seg[::-1] if p in VOW), e); la = next((a for p, a, b in seg[::-1] if p in VOW), e); f = f * (1 + up) * np.interp(t, [la + .3 * (lv - la), e], [1., .82]); return ndimage.gaussian_filter1d(f, 5)
# --- larynx, pressure, velum -----------------------------------------------
def folds(seg, T):
    t = np.arange(T) * .005; g = np.full(T, .045); n = 0; bump = lambda a, u, h, b, w: np.sin(np.pi / 2 * np.minimum(np.clip((t - a) / max(u - a, .01), 0, 1), np.clip((b - t) / max(b - h, .01), 0, 1))) * (w - .045) * (t > a) * (t < b)
    while n < len(seg):
        p, a, b = seg[n]
        if p in VLESS:
            m = n
            while m + 1 < len(seg) and seg[m + 1][0].rstrip('+') in VLESS: m += 1
            e = seg[m][2]; rel = [x for x in seg[n:m + 1] if x[0].endswith('+')]; fr = [x for x in seg[n:m + 1] if x[0] in ('s', 'ʃ', 'h')]
            if fr and rel and rel[-1][2] - rel[-1][1] < .03: g += bump(fr[0][1] - .015, fr[0][1] + .05, fr[0][2] - .03, e - .005, .28)
            elif fr and not rel: g += bump(fr[0][1] - .015, fr[0][1] + .05, max(fr[-1][2] - .07, fr[0][1] + .05), fr[-1][2] - .008, .28)
            elif rel: pk = rel[-1][1]; a0 = fr[0][1] - .015 if fr else max(a, pk - .06); g += bump(a0, pk, pk, e - .01, .30)
            else: g[(t > a + .005) & (t < b - .005)] = .02
            n = m
        elif p == 'z': g[(t >= a) & (t < b)] = .06 if n < len(seg) - 1 else .12
        elif p == 'v': g[(t >= a) & (t < b)] = .065
        n += 1
    g[t < seg[0][1] - .015] = .2; g[t > seg[-1][2]] = .2; return ndimage.gaussian_filter1d(g, .8)
def breath(seg, acc, T, ps=7.6):
    t = np.arange(T) * .005; a, b = seg[0][1], seg[-1][2]; p = np.full(T, ps) * np.interp(t, [a, b], [1.04, .92])
    for x, y in acc: p += .5 * np.exp(-((t - .5 * (x + y)) / .08) ** 2 / 2)
    for q, x, y in seg:
        if q == 'ə': p -= 2.8 * np.exp(-((t - .5 * (x + y)) / .05) ** 2 / 2)          # weak syllables get less push
    return p * np.clip((t - a + .05) / .05, .03, 1) * np.clip(1 - (t - b + .01) / .06, .03, 1)
def velum(seg, T, top=.5):
    t = np.arange(T) * .005; v = np.zeros(T)
    for p, a, b in seg:
        if p == 'n': v[(t >= a - .04) & (t < b - .01)] = top
    v = ndimage.gaussian_filter1d(v, 4)
    for p, a, b in seg:
        if p.rstrip('+') in STOP | {'s', 'z', 'ʃ'}: v[(t >= a + .01) & (t < b)] = 0.          # shut where pressure must build up
    return ndimage.gaussian_filter1d(v, 1.)
# --- practice ----------------------------------------------------------------
import os; WIN = tuple(map(float, os.environ.get('WIN', '.3,.7').split(','))); SMOOTH = float(os.environ.get('SMOOTH', .05)); TIPW = float(os.environ.get('TIPW', .7)); UNDER = 1.; KN = 6; TF = f4([.03, .03, .06])
def parts(seg):
    """Targets in time: (name, start, end) with the diphthongs split and /h/ given the posture of its vowel."""
    o = []
    for n, (p, a, b) in enumerate(seg):
        if p.endswith('+'): continue
        if p in PARTS: (n1, _, _), (n2, _, _) = PARTS[p]; o += [(n1, a, a + .5 * (b - a)), (n2, a + .72 * (b - a), b)]
        elif p == 'h': continue
        else: o.append((p, a, b))
    return o
def commands0(T_, leave=()):
    """First guess per sound: the commands found for it in the film's words, or in the sentences."""
    L, _, known, idx = setup(); U = {p: np.array(dec(jnp.array(L['P'])))[i] for p, i in idx.items()}
    for i in (0, 1):
        if f's{i}' in leave: continue
        K = pickle.load(open(f'{DATA}/fitsound_picown_{i}.pkl', 'rb')); t = K['case']['t0'] + np.arange(len(K['V'])) * DT
        for p, a, b in SEG[i]:
            for nm, x, y in PARTS.get(p, ((p, .35, .8),)):
                if nm not in U and not p.endswith('+'): U[nm] = K['V'][(t >= a + x * (b - a)) & (t <= a + y * (b - a))].mean(0)
    return lambda p: U.get(p, U['ə'])
def speaker(leave=()): return np.mean([pickle.load(open(f'{DATA}/fitsound_v3_{i}.pkl', 'rb'))['g'] for i in (0, 1) if f's{i}' not in leave], 0)
EXTRA = [None]          # a further goal for the movements: a function of tongue state, jaw, and lips over time (control/joint.py)
def practice(seg, T, targets, U0, g, corr=None, start=None, n=350, sharp=1.):
    """Commands for the whole sentence. corr: what to aim beside the target in each part, from what was heard."""
    P = parts(seg); t = np.arange(T) * DT; m = len(P); corr = np.zeros((m, 3)) if corr is None else corr; nk = T // KN + 2; tk = np.arange(T) / KN; i0 = tk.astype(int); fr = f4(tk - i0)[:, None]; W = np.zeros((T, m)); Wm = np.zeros((T, m))
    for k, (p, a, b) in enumerate(P):
        x, y = WIN if p not in TWO else (.15, .85); a1, b1 = a + x * (b - a), a + y * (b - a); W[:, k] = np.clip(np.minimum((t - a1) / .015 + 1, (b1 - t) / .015 + 1), 0, 1); Wm[:, k] = np.clip(np.minimum((t - a) / .01 + 1, (b - t) / .01 + 1), 0, 1)
    F = np.array([targets[p]['F'] + corr[k] if targets[p]['F'] is not None else np.zeros(3) for k, (p, _, _) in enumerate(P)]); hasF = np.array([targets[p]['F'] is not None for p, _, _ in P], float); som = np.array([targets[p]['som'] for p, _, _ in P]); lip = np.array([targets[p]['lips'] for p, _, _ in P]); lh = np.array([targets[p]['lh'] for p, _, _ in P]); wS = np.zeros((m, 6)); wL = np.zeros((m, 2))
    for k, (p, _, _) in enumerate(P):
        if p in TIP: wS[k] = [1 / .05, 1 / .10, TIPW / .15, TIPW / 1., TIPW / .3, TIPW / 3.]; wL[k] = [.3, .5]; som[k, 0] = {'s': .08, 'z': .08, 'ʃ': .1, 'ð': .08}.get(p, .0)
        elif p in 'kg': wS[k] = [0, 0, 1 / .05, 1 / .8, 1 / .5, 0]; wL[k] = [.3, .5]; som[k, 2] = .0
        elif p in 'pbv': wS[k] = 0; wL[k] = [8., 1.]; lip[k, 0] = .02 if p != 'v' else .1
        else: wS[k] = np.array([1, 1, 1, .5, 1, .2]) / .45; wL[k] = [4., 3.]
        if p == 'ʃ': wL[k] = [2., 4.]
        if p in ('w',): wS[k] = 0; lip[k] = [.42, .2]; wL[k] = [8., 4.]
        if p in ('u', 'oʊ2', 'ɚ', 'ʊ'): wL[k] = [6., 4.]
    c = np.array([.5 * (a + b) for _, a, b in P]); o = np.argsort(c); lh_t = f4(ndimage.gaussian_filter1d(np.interp(t, c[o], lh[o]), 8)); to = lambda U: np.concatenate([np.log(np.clip(U[:, :NA], .01, .95) / (1 - np.clip(U[:, :NA], .01, .95))), np.arctanh(np.clip(U[:, NA:] / 3, -.95, .95))], 1); kt = np.arange(nk) * KN * DT
    if start is None: U = np.stack([np.interp(kt + .02, c[o], v) for v in np.stack([U0(P[j][0]) for j in o]).T], 1); q0 = dict(P=f4(to(U)), L=f4(np.stack([np.interp(kt, c[o], lip[o, j]) for j in (0, 1)], 1)), sb=f4(0.))
    else: q0 = start
    W, Wm, F, hasF, som, wS, lip, wL, G = map(f4, (W, Wm, F, hasF, som, wS, lip, wL, g)); hub = lambda r: jnp.sqrt(1 + r ** 2) - 1; ur = f4(sum((((t >= a) & (t < b)) * (2. if p == 'ʃ' else 1.) for p, a, b in P if p in ('ɚ', 'ʃ')), np.zeros(T))); g0 = f4(np.asarray(U0('ə'))[NA:]); s2 = slice(None, None, 2)
    def path(q): U = dec(q['P']); V = U[i0] * (1 - fr) + U[i0 + 1] * fr; L = q['L'][i0] * (1 - fr) + q['L'][i0 + 1] * fr; return V, play(V, V[0, :NA], g0), jnp.stack([jnp.maximum(L[:, 0], .02), L[:, 1]], 1)
    def feel(z, j, l, h, r, sb):
        P_ = surface(z)[:NT]; s = senses(P_, jaw(j), l, h)[3:9]; (A, L), _ = tract(P_, jaw(j), h, l); A = extra(A, 0., jnp.where(r > 1.5, UNDER, jnp.minimum(r, 1.) * 4 * jax.nn.sigmoid(sb)), G) - .006; A = .22 + .05 * jax.nn.softplus((A - .22) / .05); return jnp.concatenate([jnp.log(formants_from_area(A, L)), s])
    def loss(q):
        V, (z, j), L = path(q); S = jax.vmap(lambda z, j, l, h, r: feel(z, j, l, h, r, q['sb']))(z[s2], j[s2], L[s2], lh_t[s2], ur[s2]); ef = (hub((S[:, None, :3] - F) / (TF / sharp)).sum(-1) * hasF * W[s2]).sum() / W[s2].sum(); es = (hub((S[:, None, 3:] - som) * wS).sum(-1) * Wm[s2]).sum() / Wm[s2].sum(); el = (hub((L[s2][:, None] - lip) * wL).sum(-1) * Wm[s2]).sum() / Wm[s2].sum()
        return ef + es + el + 3. * (V[:, :NA] ** 2).sum(1).mean() + SMOOTH * (jnp.diff(q['P'], axis=0) ** 2).sum(1).mean() + 2. * (jnp.diff(q['L'], 2, axis=0) ** 2).mean() + .3 * (jnp.diff(q['L'], axis=0) ** 2).mean() + (0. if EXTRA[0] is None else EXTRA[0](z, j, L))
    q, h = jax.jit(lambda q: adam(loss, q, n, .04))(q0); V, (z, j), L = jax.jit(path)(q); S = np.array(jax.jit(jax.vmap(lambda z, j, l, h, r: feel(z, j, l, h, r, q['sb'])))(z, j, L, lh_t, ur)); w = np.array(W); Fm = (w.T @ S[:, :3]) / np.maximum(w.sum(0)[:, None], 1e-6)
    (A, Ls), _ = jax.jit(jax.vmap(lambda z, j, l, h: tract(surface(z)[:NT], jaw(j), h, l)))(z, j, L, lh_t); A = jax.vmap(lambda a, r: extra(a, 0., jnp.where(r > 1.5, UNDER, jnp.minimum(r, 1.) * 4 * jax.nn.sigmoid(q['sb'])), G))(A, ur)
    return dict(q=q, z=np.array(z), j=np.array(j), V=np.array(V), lips=np.array(L), lh=np.array(lh_t), A=np.array(A), L=np.array(Ls), F=Fm, S=S, parts=P, h=np.array(h))
BITE = 1.2; OUT = signal.butter(2, 4500, fs=FS, output='sos'); EQ2 = signal.firwin2(257, np.r_[0, np.array([150, 300, 476, 700, 952, 1200, 1511, 1904, 2400, 3023, 3809]) / 8000, 1.], 10 ** (np.r_[0, 0, 1.5, 0, -4, -1.6, .7, 4, 6.5, 2.5, 3.7, 0, 0] / 20))          # the film's average spectrum up to 3.8 kHz, without its dull upper end
CUT = [True]; TDPAR = {}          # the output filter at 4.5 kHz, and further settings of the synthesizer
def finish(y, cut=None): return signal.fftconvolve(y, EQ2, 'same') if not (CUT[0] if cut is None else cut) else signal.fftconvolve(signal.sosfilt(OUT, y), EQ2, 'same')
def register(seg, T): Q_.append(dict(t0=0., x=np.zeros((T, 13)))); SEG.append(seg); return len(SEG) - 1          # so that film/say.py's rules for consonants apply to new speech too
def voice_it(K, seg, acc, T, f0, g, rounds=4, ps=None, ga=None, seed=0, side=.4):
    """Sound from the plan. The tension of the folds is corrected until the pitch that comes out follows the intended one."""
    si = register(seg, T); A = SAY.constrict(K['A'], si, side); ex = SAY.push(si, SAY.PUSH); _, vf, nose = constants(f4(g)); vel = velum(seg, T) * float(vf); ga = folds(seg, T) if ga is None else ga; ps = breath(seg, acc, T) if ps is None else ps; c = np.full(T, .25); tk = np.arange(T) * .005; sm = np.hanning(15); sm /= sm.sum()
    for r in range(rounds + 1):
        y, o = td.synth(A, K['L'], ps, c, ga, vel, ANL, TA, LC, par={**dict(bite=BITE), **TDPAR}, seed=seed, full=True, grow=ex, nose=(np.array(nose), td.NOSE_L)); t, f1 = td.cycles(o[:, 5])
        if r == rounds: break
        fm = np.interp(tk, t, signal.medfilt(f1, 5)); w = np.array([np.min(abs(t - x)) < .012 for x in tk]).astype(float) * (ga < .06); ef = np.clip(np.log(f0 / fm), -.3, .3); s = np.convolve(ef * w, sm, 'same') / np.maximum(np.convolve(w, sm, 'same'), 1e-3); c = np.clip(c + .8 * np.interp(tk, tk[w > 0], s[w > 0]), 0, .8)
    return y, dict(o=o, c=c, ps=ps, A=A, si=si)
def hear(y, P, f=FS):
    """Formants of the model's own sound in the middle of each part, measured as in the film."""
    x = signal.resample_poly(y, 11025, FS); o = []
    for p, a, b in P:
        R = [lpc_formants(x, 11025, a + u * (b - a), win=.022) for u in np.linspace(.3, .8, 7)]; R = [r[:3] for r in R if len(r) >= 3 and 200 < r[0] < 950 and r[1] < 2700 and r[1] > r[0] + 150 and 1400 < r[2] < 3600]; o.append(np.log(np.median(R, 0)) if len(R) >= 3 else np.full(3, np.nan))
    return np.array(o)
def say_new(seg, acc, T, targets, U0, g, trials=2, f0=None, log=print, **k):
    """Practice: plan, speak, hear, correct, plan again."""
    f0 = pitch(seg, acc, T) if f0 is None else f0; K = practice(seg, T, targets, U0, g); m = len(K['parts']); corr = np.zeros((m, 3)); goal = np.array([targets[p]['F'] if targets[p]['F'] is not None else np.full(3, np.nan) for p, _, _ in K['parts']]); y, o = voice_it(K, seg, acc, T, f0, g, **k); err = []
    for r in range(trials + 1):
        e = hear(y, K['parts']) - goal; w = ~np.isnan(e); err.append((100 * np.nanmedian(abs(np.expm1(e)), 0)).round(1).tolist()); log('trial', r, 'heard against intended, F1 to F3 off by %', err[-1])
        if r == trials: break
        corr = np.clip(corr - .7 * np.where(w, np.clip(e, -.2, .2), 0) * np.array([1, 1, .5]), -.25, .25); K = practice(seg, T, targets, U0, g, corr=corr, start=K['q'], n=150); y, o = voice_it(K, seg, acc, T, f0, g, **k)
    return y, K, dict(o, err=err, corr=corr)
