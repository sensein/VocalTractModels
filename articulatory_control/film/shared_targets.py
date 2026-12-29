"""One shared command per phoneme, learned from the single items, then used for the two sentences without refitting.

A command is 17 muscle activations (muscles) or nine positions (positions), plus the height of the larynx. It is constant for a phoneme and
moves to the next one at a constant rate, as in the tongue model of Perrier, Payan, Zandipour, and Perkell (2003). Four timing constants are
shared by all items: how long before a sound's start the shift toward it begins, and how long the shift lasts, for consonants and for vowels.
From the items: the commands and the timing constants. From the sentences: the times of the segments in the sound, the velum (open for /n/), and the
first posture. Phonemes without a learned command are passed over, and the command moves on to the next learned one during that time.
shared_targets.py learn muscles|positions FOLD (0 to 4: that part of the items left out; 5: none) | sentence muscles|positions 0|1 | report"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.sentences import *; from film.fit_sentences import LAGS; from control.muscle import NM, IQ, IP, zy, M
VER = ('muscles', 'positions'); NF = 5; NY = 11; NQ = 9; TOLq = jnp.array([.05, .10, .10, .12, .12, .06, .06, .10, 9.]); SAME = {'b': 'p'}; CONS = set('ptkbdgnszʃvð'); NOREP = ('l', 'ɚ')          # /l/ and /r/: side channels are missing from the model
def item_segments(e):
    n = e['item'].replace("'", ''); s = lambda k: e[k] * .001; cvc = len(n) == 3 and n[1] != 'ə' and n[0] == 'h' and n[2] in 'ptk'
    if n == 'iɑ': return None
    if cvc: seg = [(n[1], s('v_on') - .10, s('clo2')), (n[2], s('clo2'), s('burst2'))]
    else:
        v1 = n[1]; a = s('schwa') if False else (e['schwa'][0] if 'schwa' in e else e['voiced'][0][0]) * .001; c0 = s('clo') if e.get('clo') else s('nc') if n[2] == 'n' else s('con'); c1 = s('burst') if e.get('burst') else s('nr') if n[2] == 'n' else s('v_on'); end = s('clo2') if e.get('clo2') else s('nc') if n.endswith('n') else s('v_off'); seg = [(v1, a - .08, c0), (n[2], c0, c1), (n[3], c1, end)]
        if e.get('clo2'): seg.append((n[4], end, s('burst2')))
        elif n.endswith('n'): seg.append(('n', end, s('v_off')))
    return seg
def film_y(t, lag): X = np.stack([np.interp(t - lag, FT['t'], FX[:, m]) for m in range(NO)], 1); return np.c_[X, np.zeros(len(X))]
def case(seg, lag, name, T=None):
    """Everything a fit or a test needs for one utterance: film posture, segment times, formants, closures."""
    t0 = seg[0][1] - .05; n = int(round((seg[-1][2] + .05 - t0) / DT)); T = T or n; t = t0 + np.arange(T) * DT; Y_ = film_y(np.minimum(t, t0 + n * DT), lag); F = np.zeros((T, 3)); wF = np.zeros(T); cl = np.zeros((T, 4)); vel = np.zeros(T)
    for p, a, b in seg:
        q = p.rstrip('+'); i = (t >= a) & (t < b)
        if q in PL and q not in 'szʃ' and not p.endswith('+'): cl[i, PL[q]] = 1
        if q == 'n': vel[(t >= a - .04) & (t < b - .01)] = .5
        if q not in CONS and q not in NOREP and not p.endswith('+'):
            for j in np.where((t > a + .02) & (t < b - .015))[0]:
                f = lpc_formants(Y, FS, t[j], win=.024)
                if len(f) >= 3 and 220 < f[0] < 900 and 650 < f[1] < 2500 and 1500 < f[2] < 3500 and f[1] < f[2] - 250: F[j] = np.log(f[:3]); wF[j] = 1
    return dict(name=name, seg=seg, t0=t0, n=n, y=Y_, F=F, wF=wF, cl=cl, vel=vel, w=(np.arange(T) < n) * 1.)
def items():
    S = [(item_segments(e), float(l), e['item']) for e, l in zip(EV, LAG_S)]; S = [s for s in S if s[0]]; T = max(int(round((s[-1][2] - s[0][1] + .10) / DT)) for s, _, _ in S); return [case(*s, T=T) for s in S]
def phones(seg, known): return [(SAME.get(p, p), a, b) for p, a, b in seg if not p.endswith('+') and SAME.get(p, p) in known]
def folds(I):
    """Left-out parts, only items whose every phoneme also occurs in an item that stays."""
    P = [set(p for p, _, _ in c['seg']) for c in I]; out = [[] for _ in range(NF)]; n = 0
    for i in np.random.default_rng(0).permutation(len(I)):
        f = n % NF; g = out[f] + [int(i)]; rest = set().union(*[P[j] for j in range(len(I)) if j not in g])
        if all(P[j] <= rest for j in g): out[f].append(int(i)); n += 1
    return out
def gates(on, cons, T, tm, shift=0.):
    """Weights (T, phones) of the commands: each ramps in at a constant rate. on: starts (steps), the first one long past. tm: lead and duration for consonants, then vowels (steps)."""
    t = jnp.arange(T)[:, None]; lead = jnp.where(cons, tm[0], tm[2]); dur = jnp.where(cons, tm[1], tm[3]); g = jnp.clip((t - (on + shift - lead)) / dur, 0, 1); g = g.at[:, 0].set(1.); nxt = jnp.concatenate([g[:, 1:], jnp.zeros((T, 1))], 1); rem = jnp.cumprod(1 - nxt[:, ::-1], 1)[:, ::-1]; return g * rem
TM0 = jnp.log(jnp.array([12., 8., 8., 12.])); time_of = lambda p: jnp.exp(jnp.clip(p, 0., 3.7))
def decode(P, ver):
    """Free numbers to commands: activations between 0 and 1, positions within the articulators' range; larynx height last."""
    lh = LO[9] + (HI[9] - LO[9]) * jax.nn.sigmoid(P[..., -1:])
    if ver == 'muscles': return jnp.concatenate([jax.nn.sigmoid(P[..., :NM]), lh], -1)
    return jnp.concatenate([jnp.array(LO[:8]) - .15 + (jnp.array(HI[:8]) - jnp.array(LO[:8]) + .3) * jax.nn.sigmoid(P[..., :8]), lh], -1)
ND = dict(muscles=NM + 1, positions=9); WP = jnp.array(OMEGA)
def simulate(U, y0, vel, ver):
    """Commands (T, ND) to postures (T, 11)."""
    def f(s, x):
        u, vc = x; y, v, am = s; p, vp = art_step(y[IP], v[IP], jnp.stack([vc, u[-1]]), omega=WP[IP])
        if ver == 'muscles': q, vq, am = M.step((y[IQ], v[IQ], am), u[:NM], 0., lh=y[9])
        else: q8, v8 = art_step(y[:8], v[:8], u[:8], omega=WP[:8]); q, vq = jnp.append(q8, 0.), jnp.append(v8, 0.)
        y = y.at[IQ].set(q).at[IP].set(p); v = v.at[IQ].set(vq).at[IP].set(vp); return (y, v, am), y
    return jax.lax.scan(f, (y0, jnp.zeros(NY), U[0, :NM] if ver == 'muscles' else jnp.zeros(NM)), (U, vel))[1]
def misfit(X, d, U, ver):
    hub = lambda r: jnp.sqrt(1 + r ** 2) - 1; W = d['w'].sum(); k = (hub((X[:, IQ] - d['y'][:, IQ]) / TOLq).sum(1) + hub((X[:, 9] - d['y'][:, 9]) / .1)) @ d['w'] / W; Z = jax.vmap(zy)(X); f = (hub((Z[:, :3] - d['F']) / jnp.array([.06, .06, .08])) * jnp.array([1., 1., .5])).sum(1) @ d['wF'] / (d['wF'].sum() + 5); c = ((jax.nn.relu(Z[:, 3:] + .05) * d['cl']) ** 2).sum() / (d['cl'].sum() + 1) * 200
    return k + .5 * f + c + ((.2 * (U[:, :NM] ** 2).sum(1) @ d['w'] / W + .01 * jnp.mean(X[:, 10] ** 2)) if ver == 'muscles' else 0.)
def adam(loss, p, n, lr=.06):
    g = jax.grad(loss); m = jax.tree.map(jnp.zeros_like, p); v = jax.tree.map(jnp.zeros_like, p)
    def it(c, i): p, m, v = c; G = g(p); G = jax.tree.map(lambda a: jnp.nan_to_num(a), G); r = jnp.sqrt(sum((a ** 2).sum() for a in jax.tree.leaves(G))); G = jax.tree.map(lambda a: a / jnp.maximum(1., r / 5), G); m = jax.tree.map(lambda a, b: .9 * a + .1 * b, m, G); v = jax.tree.map(lambda a, b: .99 * a + .01 * b * b, v, G); s = lr * (.5 * (1 + jnp.cos(jnp.pi * i / n)) + .02); return (jax.tree.map(lambda q, a, b: q - s * (a / (1 - .9 ** (i + 1))) / (jnp.sqrt(b / (1 - .99 ** (i + 1))) + 1e-8), p, m, v), m, v), loss(p)
    (p, _, _), h = jax.lax.scan(it, (p, m, v), jnp.arange(n)); return p, h
def pack(C, known, idx):
    """Phone numbers and start times as arrays of one length."""
    n = max(len(phones(c['seg'], known)) for c in C); J, ON, CO = [], [], []
    for c in C: q = phones(c['seg'], known); q = q + [q[-1]] * (n - len(q)); J.append([idx[p] for p, _, _ in q]); ON.append([(a - c['t0']) / DT if k < len(phones(c['seg'], known)) else 1e6 for k, (_, a, _) in enumerate(q)]); CO.append([p in CONS for p, _, _ in q])
    return jnp.array(J), jnp.array(ON), jnp.array(CO)
def arrays(C): return {k: jnp.array(np.stack([c[k] for c in C])) for k in ('y', 'F', 'wF', 'cl', 'vel', 'w')}
def start_values(C, known, ver):
    """First guess: for positions the mean film posture of the phoneme, for muscles low activation everywhere."""
    if ver == 'muscles': return jnp.full((len(known), NM + 1), -2.5).at[:, -1].set(0.)
    P = np.zeros((len(known), 9))
    for i, p in enumerate(known): v = np.concatenate([c['y'][int((a + .4 * (b - a) - c['t0']) / DT):int((a + .8 * (b - a) - c['t0']) / DT) + 1] for c in C for q, a, b in phones(c['seg'], known) if q == p]).mean(0); u = np.r_[(v[:8] - LO[:8] + .15) / (HI[:8] - LO[:8] + .3), (v[9] - LO[9]) / (HI[9] - LO[9])]; u = np.clip(u, .03, .97); P[i] = np.log(u / (1 - u))
    return jnp.array(P)
def measures(X, C):
    """Errors of each utterance: rms per articulator (cm), formants (%), and the share of closures made."""
    X = np.array(X); out = []
    for x, c in zip(X, C):
        k = slice(4, c['n']); obs = [0, 1, 2, 3, 4, 5, 6, 7, 9]; r = np.sqrt(((x - c['y'])[k][:, obs] ** 2).mean(0)); i = c['wF'] > 0; F = np.array(tformants_(jnp.array(x[i, :NO]))) if i.any() else np.zeros((0, 3)); Z = np.array(jax.vmap(zy)(jnp.array(x)))[:, 3:]; made = [float(Z[int((a - c['t0']) / DT):int((b - c['t0']) / DT) + 1, PL[p]].min() < .02) for p, a, b in c['seg'] if p in 'ptkbdgn']
        out.append(dict(name=c['name'], rms=r.round(4).tolist(), F=(100 * np.median(abs(np.expm1(F - c['F'][i])), 0)).round(2).tolist() if i.any() else None, closures=made))
    return out
tformants_ = jax.jit(jax.vmap(lambda q: jnp.log(formants_from_area(*area_function(jnp.concatenate([q, jnp.array(NEUTRAL[NO:])]), KNS)))))
def mean_of(R): r = np.array([a['rms'] for a in R]); F = np.array([a['F'] for a in R if a['F']]); return dict(rms_median_cm=np.median(r, 0).round(3).tolist(), mean_articulator_mm=round(float(10 * r[:, :8].mean()), 2), F=np.median(F, 0).round(1).tolist(), closures=round(float(np.mean(sum([a['closures'] for a in R], []))), 2))
def learn(ver, f, n=500):
    I = items(); out_ = folds(I)[f] if f < NF else []; C = [c for i, c in enumerate(I) if i not in out_]; known = sorted(set(p for c in C for p, _, _ in c['seg'])); idx = {p: i for i, p in enumerate(known)}; J, ON, CO = pack(C, known, idx); D = arrays(C)
    def path(p, j, on, co, d): U = gates(on, co, d['y'].shape[0], time_of(p['tm'])) @ decode(p['P'], ver)[j]; return U, simulate(U, d['y'][0], d['vel'], ver)
    def loss(p): return jnp.mean(jax.vmap(lambda j, on, co, d: (lambda U, X: misfit(X, d, U, ver))(*path(p, j, on, co, d)))(J, ON, CO, D)) + .02 * jnp.sum((p['tm'] - TM0) ** 2)
    p, h = jax.jit(lambda p: adam(loss, p, n))(dict(P=start_values(C, known, ver), tm=TM0)); res = dict(known=known, P=np.array(p['P']), tm=np.array(p['tm']), h=np.array(h), out=out_)
    J2, ON2, CO2 = pack(I, known, idx); D2 = arrays(I); X = jax.jit(jax.vmap(lambda j, on, co, d: path(p, j, on, co, d)[1]))(J2, ON2, CO2, D2); R = measures(X, I); res.update(X=np.array(X), R=R)
    if f == NF:          # separate commands for each item, timing constants shared: what the constant commands can do at best
        def loss1(q): return jnp.mean(jax.vmap(lambda P, on, co, d: (lambda U: misfit(simulate(U, d['y'][0], d['vel'], ver), d, U, ver))(gates(on, co, d['y'].shape[0], time_of(q['tm'])) @ decode(P, ver)))(q['P'], ON2, CO2, D2)) + .02 * jnp.sum((q['tm'] - TM0) ** 2)
        q, _ = jax.jit(lambda q: adam(loss1, q, n))(dict(P=p['P'][J2], tm=p['tm'])); X = jax.jit(jax.vmap(lambda P, on, co, d: simulate(gates(on, co, d['y'].shape[0], time_of(q['tm'])) @ decode(P, ver), d['y'][0], d['vel'], ver)))(q['P'], ON2, CO2, D2); res['own'] = measures(X, I)
    print(ver, f, 'loss', h[0].round(2), h[-1].round(3), 'timing ms', (5 * np.exp(res['tm'])).round(0), 'learned items', mean_of([r for i, r in enumerate(R) if i not in out_]), 'left out', mean_of([R[i] for i in out_]) if out_ else '', 'own commands', mean_of(res['own']) if f == NF else ''); pickle.dump(res, open(f'{DATA}/shared_{ver}_{f}.pkl', 'wb'))
def sentence(ver, si, n=500):
    """The sentence from the shared commands; then with parts fitted to the sentence, to see where the error comes from."""
    L = pickle.load(open(f'{DATA}/shared_{ver}_{NF}.pkl', 'rb')); known, idx = L['known'], {p: i for i, p in enumerate(L['known'])}; seg = [s for s in SEG[si]]; c = case(seg, LAGS[si], f'sentence {si + 1}'); J, ON, CO = pack([c], known, idx); D = arrays([c]); d = {k: v[0] for k, v in D.items()}; T = d['y'].shape[0]; P, tm = jnp.array(L['P']), jnp.array(L['tm']); j, on, co = J[0], ON[0], CO[0]; out = {}
    def run(q): Pq = q.get('P', P)[j] + q.get('dP', 0.); U = gates(on, co, T, time_of(q.get('tm', tm)), 12 * jnp.tanh(q['s']) if 's' in q else 0.) @ decode(Pq, ver); return U, simulate(U, d['y'][0], d['vel'], ver)
    def cost(q): U, X = run(q); return misfit(X, d, U, ver) + (.05 * jnp.mean(q['s'] ** 2) if 's' in q else 0.) + (.002 * jnp.mean(q['dP'] ** 2) if 'dP' in q else 0.)
    V = {'shared commands': {}, 'timing fitted': dict(tm=tm, s=jnp.zeros(len(j))), 'commands fitted, one per phoneme': dict(P=P), 'commands and timing fitted': dict(P=P, tm=tm, s=jnp.zeros(len(j))), 'a command for every segment': dict(dP=jnp.zeros((len(j), ND[ver])))}
    for nm, q in V.items():
        if q: q, _ = jax.jit(lambda q: adam(cost, q, n))(q)
        U, X = jax.jit(run)(q); out[nm] = dict(X=np.array(X), U=np.array(U), q={k: np.array(v) for k, v in q.items()}, R=measures([X], [c])[0]); print(ver, si + 1, nm, mean_of([out[nm]['R']]), flush=True)
    pickle.dump(dict(case=c, out=out, known=known), open(f'{DATA}/shared_{ver}_sentence{si}.pkl', 'wb'))
def report():
    """Results of all runs beside a still tongue (the mean posture of the items), and where in the sentences the errors lie. Writes results/shared_targets.json."""
    I = items(); Yn = np.concatenate([c['y'][4:c['n']] for c in I]).mean(0); obs = [0, 1, 2, 3, 4, 5, 6, 7]; mm = lambda e: round(float(10 * np.sqrt((e ** 2).mean(0)).mean()), 2); out = dict(folds=folds(I))
    still = [measures([np.tile(Yn, (len(c['y']), 1))], [c])[0] for c in I]; out['items, still tongue'] = mean_of(still)
    for v in VER:
        A = [pickle.load(open(f'{DATA}/shared_{v}_{f}.pkl', 'rb')) for f in range(NF + 1)]; o = out[v] = {}; o['learned on all items'] = mean_of(A[NF]['R']); o['own commands for each item'] = mean_of(A[NF]['own']); L = [a['R'][i] for a in A[:NF] for i in a['out']]; o['items left out'] = mean_of(L); o['items left out, still tongue'] = mean_of([still[i] for a in A[:NF] for i in a['out']]); o['timing ms: consonant lead, consonant shift, vowel lead, vowel shift'] = (1000 * DT * np.exp(A[NF]['tm'])).round(0).tolist()
        for si in (0, 1):
            Q = pickle.load(open(f'{DATA}/shared_{v}_sentence{si}.pkl', 'rb')); c, R = Q['case'], Q['out']; t = c['t0'] + np.arange(len(c['y'])) * DT; k = np.zeros(len(t), int); cls = np.full(len(t), 'none', object)
            for p, a, b in c['seg']: q = SAME.get(p.rstrip('+'), p.rstrip('+')); cls[(t >= a) & (t < b)] = 'l or r' if q in NOREP else 'learned' if q in Q['known'] else 'not learned'
            S = o[f'sentence {si + 1}'] = {'still tongue': dict(mm=mm((Yn - c['y'])[4:c['n']][:, obs]))}
            for nm, r in R.items(): S[nm] = dict(mm=r['R']['rms'] and round(10 * float(np.mean(r['R']['rms'][:8])), 2), F_percent=r['R']['F'], closures=round(float(np.mean(r['R']['closures'])), 2))
            X = R['shared commands']['X']; S['shared commands, mm by kind of sound'] = {n: [mm((X - c['y'])[cls == n][:, obs]), round(float((cls == n).mean()), 2)] for n in ('learned', 'not learned', 'l or r') if (cls == n).any()}; vow = [(p, a, b) for p, a, b in c['seg'] if p in Q['known'] and p not in CONS]; V = []
            for p, a, b in vow: i = (t >= a + .25 * (b - a)) & (t < a + .75 * (b - a)); f, m = c['y'][i].mean(0), X[i].mean(0); V.append((b - a, 10 * (m[0] - f[0]), np.hypot(*(m - Yn)[1:3]) / max(np.hypot(*(f - Yn)[1:3]), .15)))
            V = np.array(V); S['learned vowels: jaw opening beyond the film mm, tongue body excursion from rest over the film, correlation of each with duration'] = [round(float(np.median(-V[:, 1])), 2), round(float(np.median(V[:, 2])), 2), round(float(np.corrcoef(V[:, 0], -V[:, 1])[0, 1]), 2), round(float(np.corrcoef(V[:, 0], V[:, 2])[0, 1]), 2), len(V)]
            S['back closures: tongue body too far forward, mm'] = [(p, round(float(10 * (X - c['y'])[(t >= a) & (t < b)][:, 1].mean()), 1)) for p, a, b in c['seg'] if p in 'kg']
    json.dump(out, open('results/shared_targets.json', 'w'), indent=1); return out
if __name__ == '__main__':
    if sys.argv[1] == 'report': print(json.dumps(report(), indent=0)[:9000])
    if sys.argv[1] == 'learn': learn(sys.argv[2], int(sys.argv[3]))
    if sys.argv[1] == 'sentence': sentence(sys.argv[2], int(sys.argv[3]))
    if sys.argv[1] == 'list':
        I = items(); print([(c['name'], [(p, round(b - a, 3)) for p, a, b in c['seg']]) for c in I]); print(folds(I)); known = set(p for c in I for p, _, _ in c['seg']); 
        for si in (0, 1): tot = sum(b - a for _, a, b in SEG[si]); un = {}; [un.__setitem__(p, un.get(p, 0) + b - a) for p, a, b in SEG[si] if SAME.get(p.rstrip('+'), p.rstrip('+')) not in known]; print('sentence', si + 1, 'without a learned command', {k: round(v, 3) for k, v in un.items()}, 'share of time', round(sum(un.values()) / tot, 2))
