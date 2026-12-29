"""One shared command per phoneme for the deformable tongue, learned from the single items and used for the two sentences without refitting.

As film/shared_targets.py (same items, same left-out parts, same timing scheme), but the command is 12 activations of the muscles of vt/hydrostat.py plus a posture of
the jaw and hyoid, and the fit is to the traced contour itself. The tongue at rest comes from the network of film/tongue_net.py; it approaches that
shape as a critically damped mass, with the stiffness of the tongue body in vt/muscles.py.
shared_tongue.py learn FOLD (0 to 4, or 5 for all) | sentence 0|1 | report"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.fit_hydrostat import SH as TS
from film.shared_targets import *; from film.fit_hydrostat import cm, px, LINE, SE, make, fixed, nearest, OL, MUS as TM, HY, H3; from film.tongue_net import starts
import os; EFFORT = float(os.environ.get('EFFORT', .15)); TAG = '' if EFFORT == .15 else '_effort'          # weight of the squared activations. With .15 the learned commands peak near 30%; with 3 (EFFORT=3, files with _effort) near the 15% of the fits to single frames
f4 = lambda v: jnp.array(np.asarray(v), float); NA = len(TM); FPS = 30.005; W0 = f4([28.] * 14); WJ = 24.; TA = .02
Q = np.load('results/tongue_net.npz'); NET = {k: f4(Q[k]) for k in Q.files}; NL = 3; m_ = make(); NT = len(m_.top)
XF = np.stack([fixed(m_, k)[[0, 1, 3]].ravel() for k in range(len(LINE))]); U_ = np.arange(70, 1664); X0 = np.median(XF[U_], 0); _u, _s, JV = np.linalg.svd(XF[U_] - X0, full_matrices=False); JV = JV[:4]; JS = _s[:4] / len(U_) ** .5; print('jaw and hyoid, share of movement in four numbers', round(float((_s[:4] ** 2).sum() / (_s ** 2).sum()), 3)) if __name__ == '__main__' else None
def rest(a, j):
    """Shape numbers of the tongue at rest for activations a and jaw and hyoid numbers j."""
    x = jnp.concatenate([a, f4(X0) + (j * f4(JS)) @ f4(JV)]); h = (x - NET['mu']) / NET['s']
    for i in range(NL - 1): h = jnp.tanh(h @ NET[f'W{i}'] + NET[f'b{i}'])
    return h @ NET[f'W{NL - 1}'] + NET[f'b{NL - 1}']
def surface(z): return (NET['m0'] + (z * NET['zs']) @ NET['V']).reshape(-1, 2)
vel_low = np.stack([OL.VS['ux'], np.median(OL.UND[U_], 0)], 1); ROOF = f4(np.vstack([cm(vel_low[np.argsort(vel_low[:, 0])]), cm(OL.HARD)]))
def gap(P, a, b):
    """Smallest distance (cm) from the surface nodes a to b to the hard and soft palate."""
    q, _, _ = nearest(P[a:b], ROOF); return jnp.sqrt(((q - P[a:b]) ** 2).sum(1) + 1e-6).min()
def film_case(c, lag, M=60):
    """Traced contours at the film frames of an utterance."""
    t = c['t0'] + np.arange(c['n']) * DT; k = np.arange(int(np.ceil((t[3] - lag) * FPS)) - 48, int((t[-1] - lag) * FPS) - 47); k = k[(k > 0) & (k < len(LINE))][:M]; i = np.clip(np.round(((k + 48) / FPS + lag - c['t0']) / DT).astype(int), 0, c['n'] - 1); w = np.zeros(M); w[:len(k)] = 1; pad = lambda v: np.concatenate([v, np.repeat(v[-1:], M - len(k), 0)]); L = cm(LINE[k]); j = (XF[k] - X0) @ JV.T / JS; cl = np.zeros((M, 2)); T = np.concatenate([c['cl'][i][:, 1:3], np.zeros((M - len(k), 2))]) if c['cl'].shape[1] > 2 else cl
    return dict(L=pad(L), se=pad(SE[k]), i=pad(i), w=w, j=pad(j), cl=T, k=pad(k))
def dec(P): return jnp.concatenate([jax.nn.sigmoid(P[..., :NA]), 3 * jnp.tanh(P[..., NA:])], -1)
def play(U, a0, j0):
    """Commands (T, NA + 4) to shape numbers and jaw and hyoid numbers over time."""
    z0 = rest(a0, j0)
    def f(s, u):
        a, j, vj, z, vz = s; a = a + DT / TA * (u[:NA] - a); g = u[NA:]
        vj = (vj + DT * WJ ** 2 * (g - j)) / (1 + 2 * DT * WJ); j = j + DT * vj; vz = (vz + DT * W0 ** 2 * (rest(a, j) - z)) / (1 + 2 * DT * W0); z = z + DT * vz; return (a, j, vj, z, vz), (z, j)
    return jax.lax.scan(f, (a0, j0, jnp.zeros(4), z0, jnp.zeros(14)), U)[1]
def fit_error(z, j, d, U):
    hub = lambda r: jnp.sqrt(1 + r ** 2) - 1
    def one(i, L, se, jf, cl):
        P = surface(z[i]); T, B = P[:NT], P[NT - 1:]; q, n, k = nearest(T, L[:40]); r = ((T - q) * n).sum(1) / (.08 + se[k]); q2, n2, k2 = nearest(B, L[39:]); r2 = ((B - q2) * n2).sum(1) / (.08 + se[39 + k2]); tip = (P[NT - 1] - L[39]) / (.12 + se[39]); c = cl[0] * jax.nn.relu(gap(P, 12, NT) - .03) + cl[1] * jax.nn.relu(gap(P, 3, 14) - .03); return hub(r).mean() + .4 * hub(r2).mean() + .3 * hub(tip).sum() + .2 * hub((j[i] - jf) * f4(JS) / .1).sum() + 8 * c
    e = jax.vmap(one)(d['i'].astype(int), d['L'], d['se'], d['j'], d['cl']); return e @ d['w'] / d['w'].sum() + EFFORT * (U[:, :NA] ** 2).sum(1).mean()
def measure(z, j, d, c):
    """Distances from the traced surface to the model's (mm, root to tip), jaw and hyoid, closures, and the tip."""
    n = int(d['w'].sum()); i = d['i'][:n].astype(int); D, tips = [], []
    for a, L in zip(i, d['L'][:n]):
        P = np.array(surface(jnp.array(z[a])))[:NT]; f = np.stack([np.interp(np.linspace(0, NT - 1, 400), np.arange(NT), P[:, q]) for q in (0, 1)], 1); D.append(10 * np.hypot(*(L[:40, None] - f[None]).transpose(2, 0, 1)).min(1)); tips.append(10 * np.hypot(*(P[-1] - L[39])))
    G = [(p, round(10 * float(min(gap(jnp.array(np.array(surface(jnp.array(v)))), *((3, 14) if p in 'kg' else (12, NT))) for v in z[int((a - c['t0']) / DT):int((b - c['t0']) / DT) + 1])), 2)) for p, a, b in c['seg'] if p in 'tdnkg']
    return dict(name=c['name'], mm=round(float(np.mean(D)), 3), p50_90=np.percentile(D, [50, 90]).round(2).tolist(), tip=round(float(np.median(tips)), 2), closures=G, per_frame=np.mean(D, 1).round(2).tolist(), frames=(d['k'][:n] + 48).tolist())
def first(C, D_, known):
    """First guess: mean of the activations fitted at the nearest film frames, by phoneme."""
    K, X, A = starts(); P = np.zeros((len(known), NA + 4))
    for i, p in enumerate(known):
        ks = [int(round(((a + b) / 2 - l) * FPS)) - 48 for c, l in C for q, a, b in phones(c['seg'], known) if q == p]; a = np.mean([A[np.abs(K - k).argmin()] for k in ks], 0); j = np.mean([(XF[k] - X0) @ JV.T / JS for k in ks], 0); a = np.clip(a, .02, .9); P[i] = np.r_[np.log(a / (1 - a)), np.arctanh(np.clip(j / 3, -.95, .95))]
    return f4(P)
def pile(E): return {k: f4(np.stack([e[k] for e in E])) for k in ('L', 'se', 'i', 'w', 'j', 'cl')}
def begin(e): j = e['j'][0]; return j
def lagged():
    s = [(item_segments(e), float(l), e['item']) for e, l in zip(EV, LAG_S)]; s = [q for q in s if q[0]]; I = items(); return list(zip(I, [q[1] for q in s]))
def learn_(f, n=400):
    C = lagged(); I = [c for c, _ in C]; out_ = folds(I)[f] if f < NF else []; tr = [i for i in range(len(I)) if i not in out_]; known = sorted(set(p for i in tr for p, _, _ in I[i]['seg'])); idx = {p: i for i, p in enumerate(known)}; J, ON, CO = pack(I, known, idx); E = [film_case(c, l) for c, l in C]; D = pile(E); T = len(I[0]['y']); g0 = f4(np.stack([begin(e) for e in E])); tri = jnp.array(tr)
    def path(P, tm, on, co, j0): U = gates(on, co, T, time_of(tm)) @ dec(P); return U, play(U, U[0, :NA], j0)
    def loss(p): return jnp.mean(jax.vmap(lambda j, on, co, d, g: (lambda U, z: fit_error(*z, d, U))(*path(p['P'][j], p['tm'], on, co, g)))(J[tri], ON[tri], CO[tri], {k: v[tri] for k, v in D.items()}, g0[tri])) + .01 * jnp.sum((p['tm'] - TM0) ** 2)
    P0 = first([C[i] for i in tr], None, known); p, h = jax.jit(lambda p: adam(loss, p, n, .04))(dict(P=P0, tm=TM0)); z, j = jax.jit(jax.vmap(lambda j, on, co, g: path(p['P'][j], p['tm'], on, co, g)[1]))(J, ON, CO, g0); R = [measure(np.array(a), None, e, c) for a, e, c in zip(z, E, I)]; res = dict(known=known, P=np.array(p['P']), tm=np.array(p['tm']), h=np.array(h), out=out_, R=R, z=np.array(z, 'f4'))
    if f == NF:
        def loss1(q): return jnp.mean(jax.vmap(lambda P, on, co, d, g: (lambda U, z: fit_error(*z, d, U))(*path(P, q['tm'], on, co, g)))(q['P'], ON, CO, D, g0))
        q, _ = jax.jit(lambda q: adam(loss1, q, n, .04))(dict(P=p['P'][J], tm=p['tm'])); z, j = jax.jit(jax.vmap(lambda P, on, co, g: path(P, q['tm'], on, co, g)[1]))(q['P'], ON, CO, g0); res['own'] = [measure(np.array(a), None, e, c) for a, e, c in zip(z, E, I)]
    mean = lambda R: round(float(np.mean([r['mm'] for r in R])), 2); print(f, 'loss', h[0].round(2), h[-1].round(2), 'timing', (5 * np.exp(res['tm'])).round(0), 'learned mm', mean([R[i] for i in tr]), 'left out', mean([R[i] for i in out_]) if out_ else '', 'own', mean(res['own']) if f == NF else ''); pickle.dump(res, open(f'{DATA}/shared_fe_{f}{TAG}.pkl', 'wb'))
def sentence_(si, n=400):
    L = pickle.load(open(f'{DATA}/shared_fe_{NF}.pkl', 'rb')); known, idx = L['known'], {p: i for i, p in enumerate(L['known'])}; c = case([s for s in SEG[si]], LAGS[si], f'sentence {si + 1}'); e = film_case(c, LAGS[si], 130); J, ON, CO = pack([c], known, idx); d = {k: v[0] for k, v in pile([e]).items()}; P, tm = jnp.array(L['P']), jnp.array(L['tm']); j, on, co = J[0], ON[0], CO[0]; T = len(c['y']); g0 = f4(begin(e)); out = {}
    def run(q): Pq = q.get('P', P)[j] + q.get('dP', 0.); U = gates(on, co, T, time_of(q.get('tm', tm)), 12 * jnp.tanh(q['s']) if 's' in q else 0.) @ dec(Pq); return U, play(U, U[0, :NA], g0)
    def cost(q): U, z = run(q); return fit_error(*z, d, U) + (.05 * jnp.mean(q['s'] ** 2) if 's' in q else 0.) + (.002 * jnp.mean(q['dP'] ** 2) if 'dP' in q else 0.)
    for nm, q in {'shared commands': {}, 'timing fitted': dict(tm=tm, s=jnp.zeros(len(j))), 'commands fitted, one per phoneme': dict(P=P), 'commands and timing fitted': dict(P=P, tm=tm, s=jnp.zeros(len(j))), 'a command for every segment': dict(dP=jnp.zeros((len(j), NA + 4)))}.items():
        if q: q, _ = jax.jit(lambda q: adam(cost, q, n, .04))(q)
        U, (z, jj) = jax.jit(run)(q); out[nm] = dict(z=np.array(z), U=np.array(U), R=measure(np.array(z), None, e, c)); r = out[nm]['R']; print(si + 1, nm, r['mm'], r['p50_90'], 'tip', r['tip'], r['closures'], flush=True)
    pickle.dump(dict(case=c, e=e, out=out, known=known), open(f'{DATA}/shared_fe_sentence{si}.pkl', 'wb'))
def slide(P0, P1, y=.5):
    """Forward movement of the tongue body from one contour to another, mm: change of the middle between its rear and front at a height of 5 to 15 mm below its top. The point of
    contact itself is no use, because it jumps along a flat contact."""
    def mid(P): f = np.stack([np.interp(np.linspace(0, len(P) - 1, 800), np.arange(len(P)), P[:, q]) for q in (0, 1)], 1); t = f[:, 1].argmax(); r = []; [r.append((np.interp(f[t, 1] - h, f[:t, 1], f[:t, 0]) + np.interp(-(f[t, 1] - h), -f[t:, 1], f[t:, 0])) / 2) for h in (.5, .75, 1.)]; return np.mean(r)
    return round(10 * float(mid(P1) - mid(P0)), 1)
def report():
    """All runs on one measure, the distance from the traced surface to the model's surface, beside the earlier muscle model (vt/face.py) with shared commands and a tongue that stays still."""
    from film.compare_video import model_tongue; C = lagged(); E = [film_case(c, l) for c, l in C]; I = [c for c, _ in C]; L = [pickle.load(open(f'{DATA}/shared_fe_{f}.pkl', 'rb')) for f in range(NF + 1)]; mean = lambda v: round(float(np.mean(v)), 2); out = {}
    dist = lambda P, L_: 10 * np.hypot(*(L_[:, None] - np.stack([np.interp(np.linspace(0, len(P) - 1, 500), np.arange(len(P)), P[:, q]) for q in (0, 1)], 1)[None]).transpose(2, 0, 1)).min(1)
    still = cm(np.median(LINE[U_], 0))[:40]; ref = lambda e: mean([dist(still, e['L'][q][:40]).mean() for q in range(int(e['w'].sum()))])
    def rigid(X, e): n = int(e['w'].sum()); M_ = model_tongue(X[e['i'][:n].astype(int)][:, :13] if X.shape[1] >= 13 else np.c_[X[e['i'][:n].astype(int)][:, :10], np.tile(np.array(NEUTRAL[10:13]), (n, 1))]); return mean([dist(cm(P), e['L'][q][:40]).mean() for q, P in enumerate(M_)])
    old = [pickle.load(open(f'{DATA}/shared_muscles_{f}.pkl', 'rb')) for f in range(NF + 1)]; lo = [(f, i) for f in range(NF) for i in L[f]['out']]
    out['items, mm'] = dict(learned=mean([r['mm'] for r in L[NF]['R']]), own_commands=mean([r['mm'] for r in L[NF]['own']]), left_out=mean([L[f]['R'][i]['mm'] for f, i in lo]), still_tongue=mean([ref(e) for e in E]), still_tongue_left_out=mean([ref(E[i]) for _, i in lo]), earlier_muscle_model_learned=mean([rigid(old[NF]['X'][i], E[i]) for i in range(len(E))]), earlier_muscle_model_left_out=mean([rigid(old[f]['X'][i], E[i]) for f, i in lo]))
    cl = lambda R: [round(float(np.mean([g < t for r in R for _, g in r['closures']])), 2) for t in (.5, 1.)]; out['closures, share with a gap under 0.5 and 1 mm'] = dict(learned=cl(L[NF]['R']), left_out=cl([L[f]['R'][i] for f, i in lo])); out['timing ms: consonant lead, consonant shift, vowel lead, vowel shift'] = (1000 * DT * np.exp(L[NF]['tm'])).round(0).tolist(); out['commands, percent'] = {p: {TS[i]: int(round(100 * a[i])) for i in np.argsort(-a)[:5] if a[i] > .02} for p, a in zip(L[NF]['known'], 1 / (1 + np.exp(-L[NF]['P'][:, :NA])))}
    for si in (0, 1):
        Q_ = pickle.load(open(f'{DATA}/shared_fe_sentence{si}.pkl', 'rb')); o = pickle.load(open(f'{DATA}/shared_muscles_sentence{si}.pkl', 'rb')); e, c = Q_['e'], Q_['case']; tt = c['t0'] + e['i'][:int(e['w'].sum())] * DT; cls = np.array(['none'] * len(tt), object)
        for p, a, b in c['seg']: q = SAME.get(p.rstrip('+'), p.rstrip('+')); cls[(tt >= a) & (tt < b)] = 'l or r' if q in NOREP else 'learned' if q in Q_['known'] else 'not learned'
        S_ = out[f'sentence {si + 1}, mm'] = {n: r['R']['mm'] for n, r in Q_['out'].items()}; S_['still tongue'] = ref(e); S_['earlier muscle model, shared commands'] = rigid(o['out']['shared commands']['X'], e); pf = np.array(Q_['out']['shared commands']['R']['per_frame']); S_['shared commands by kind of sound'] = {n: [mean(pf[cls == n]), round(float((cls == n).mean()), 2)] for n in ('learned', 'not learned', 'l or r') if (cls == n).any()}; S_['closures under 1 mm, shared commands'] = cl([Q_['out']['shared commands']['R']])[1]
    from film.mark_sets import closures; sl = {}
    for c, n, a, b in closures('kg'):
        k = np.arange(int(np.ceil(a * FPS)) - 48, int(b * FPS) - 47)
        if len(k) < 2: continue
        v = sl[f'{c} {n}, frames {k[0] + 48} to {k[-1] + 48}'] = dict(film=slide(cm(LINE[k[0]])[:40], cm(LINE[k[-1]])[:40])); w = [(e, z) for c_, e, z in zip(I, E, L[NF]['z']) if c_['name'].replace("'", '') == n.replace("'", '')] or ([(Q_['e'], Q_['out']['shared commands']['z']) for Q_ in [pickle.load(open(f'{DATA}/shared_fe_sentence{int(n[-1]) - 1}.pkl', 'rb'))]] if n[-1] in '12' else [])
        for e, z in w: i = [int(e['i'][np.where(e['k'] == q)[0][0]]) for q in (k[0], k[-1]) if (e['k'] == q).any()]; v.update(model=slide(*(np.array(surface(jnp.array(z[q])))[:NT] for q in i))) if len(i) == 2 else None
    out['forward movement of the tongue body during /k/ and /g/, mm'] = sl; json.dump(out, open('results/shared_tongue.json', 'w'), indent=1, ensure_ascii=False); print(json.dumps(out, ensure_ascii=False))
if __name__ == '__main__':
    if sys.argv[1] == 'report': report()
    if sys.argv[1] == 'learn': learn_(int(sys.argv[2]))
    if sys.argv[1] == 'sentence': sentence_(int(sys.argv[2]))
