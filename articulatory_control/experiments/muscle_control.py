"""Muscle commands against position commands for the four laws (predictions M1 to M5 and L1 to L4 in PREDICTIONS.md).
muscle_control.py film PART N | join | shift | adapt | load | spread"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from control.utter import *; from control.muscle import *; from film.paths import DATA
k = jax.random.PRNGKey(0); np.set_printoptions(precision=3, suppress=True, linewidth=170); OFF = dict(aud=0., som=0., tac=0.); r3 = lambda v: np.round(np.array(v, float), 3).tolist()
def save(n, d): p = pathlib.Path('results/muscle_control.json'); R = json.load(open(p)) if p.exists() else {}; R[n] = d; json.dump(R, open(p, 'w'), indent=0, default=float)
y11 = lambda x: jnp.r_[jnp.array(x)[:NO], 0.]
def film(part, n, only=None):
    from film.fit_controller import EV, LAG_S, spec, TT, OBS
    z = jnp.zeros((TT, M.NQ)); f = jnp.zeros(TT); G = G0._replace(som=.04); R = []
    for i in (only or range(part, 26, n)):
        S, x0, m = spec(EV[i], LAG_S[i]); w = slice(20, m['vend']); d = lambda x: np.sqrt(((np.array(x)[w][:, OBS] - m['x'][w][:, OBS]) ** 2).mean(0)); u, S2, h = learn_m(S, jnp.tile(posture_cmd(y11(x0)), (TT, 1)), x0, n=100, film=True, g=G); o = run_m('DIVA', S2, u, x0, z, f, k, G); ff = run_m('DIVA', S2, u, x0, z, f, k, G._replace(**OFF)); r = dict(item=EV[i]['item'], rms=r3(d(o['x'])), rms_ff=r3(d(ff['x'])), F=r3(score(S, o)['F']), F_ff=r3(score(S, ff)['F']))
        keep = lambda q: {n: np.array(q[n], 'f4') for n in ('x', 'F', 'p', 'av', 'af', 'ah') + (('act', 'y') if 'act' in q else ('u',))}; laws = dict(DIVA=keep(ff))
        for law in ('SFC', 'TD', 'ART'):
            q = run_m(law, S2, u, x0, z, f, k, G0); q0 = run(law, S, S.xref, x0, jnp.zeros((TT, 13)), f, k, G0); laws[law], laws[law + ' position'] = keep(q), keep(q0); r[law] = dict(muscle=r3(d(q['x'])), position=r3(d(q0['x'])), F=r3(score(S, q)['F']), F_position=r3(score(S, q0)['F']))
        r['trials'] = [r3(d(h[j]['x']).mean()) for j in (0, 5, 10, 20, 40, 60, 80, 99)]; R.append(r); pickle.dump(dict(laws=laws, item=EV[i]['item'], t0=m['t0'], lag=m['lag'], u=np.array(u), act=np.array(ff['act']), y=np.array(ff['y']), x=np.array(ff['x']), film=m['x'], vend=m['vend'], ir=m['ir'], ic=m['ic'], F=np.array(ff['F'])), open(f'{DATA}/mc_{i}.pkl', 'wb')); print(r['item'], r['rms_ff'], r['F_ff'], flush=True)
    json.dump(R, open(f'{DATA}/mc_film_{part}{"_p" if only else ""}.json', 'w'))
def join():
    from film.fit_controller import OBS, EV; R = list({r['item']: r for q in sorted(pathlib.Path(DATA).glob('mc_film_*.json'), key=lambda q: '_p' in q.name) for r in json.load(open(q))}.values()); P = json.load(open('results/film_fit_film.json')); med = lambda v: np.median(np.array(v), 0).round(3).tolist(); A = {}
    out = dict(articulators=[NAMES[i] for i in OBS], n=len(R), DIVA=dict(muscle=med([r['rms_ff'] for r in R]), position=med([r['rms_ff'] for r in P]), F=med([r['F_ff'] for r in R]), F_position=med([r['F_ff'] for r in P])), **{l: {q: med([r[l][q] for r in R]) for q in R[0]['SFC']} for l in ('SFC', 'TD', 'ART')})
    for i in range(26):
        q = pickle.load(open(f'{DATA}/mc_{i}.pkl', 'rb')); n = EV[i]['item']; v = n[1] if n[1] != 'ə' else n[4]; a, b = (20, q['ic'] - 8) if n[1] != 'ə' else (q['ir'] + 14, q['vend'] - 6); A.setdefault(v, []).append(q['act'][a:max(b, a + 5)].mean(0)); C = n[-1] if n[1] != 'ə' else n[3]; A.setdefault('closure ' + C, []).append(q['act'][q['ic'] - 2:q['ir']].mean(0))
    out['activation_pct'] = {v: dict(zip(M.SH, (100 * np.mean(a, 0)).round(1).tolist())) for v, a in A.items()}; out['trials'] = dict(at=[1, 6, 11, 21, 41, 61, 81, 100], mean_rms=np.median([r['trials'] for r in R], 0).round(3).tolist()); save('film', out); print(json.dumps(out, ensure_ascii=False))
def steady(v='E', T=240):
    S, St, e = cv('d', v); f = lambda a, i: jnp.tile(a[i][None], (T,) + (1,) * (a.ndim - 1)); i = e['T'] - 5; mk = lambda s: s._replace(F=f(s.F, i), wF=jnp.ones(T), c=f(s.c, i), wc=f(s.wc, i) * (1. if s is St else 0.), lar=f(s.lar, i), xref=f(s.xref, i)); x0 = np.array(e['x0']); x0[:NO] = posture(v); x0[12] = 8.; return mk(S), mk(St), jnp.array(x0), T
def settle(S, x0, T, u=None):
    """The resting posture of a constant command, reached with feedback off, so that nothing moves before the test."""
    u = jnp.tile(posture_cmd(y11(x0)), (T, 1)) if u is None else u; o = run_m('ART', wide(S), u, x0, jnp.zeros((T, M.NQ)), jnp.zeros(T), k, G0._replace(**OFF)); y = o['y'][-1]; return jnp.r_[y[:NO], x0[NO:], y[10]], u
def shift():
    S, St, x0, T = steady(); z = jnp.zeros((T, 13)); z9 = jnp.zeros((T, M.NQ)); f0 = jnp.zeros(T); on = 60; fs = f0.at[on:].set(.25); xm, um = settle(S, x0, T); up = jnp.tile(x0[:NO], (T, 1)); out = {}; B = np.array(motor(y11(xm), um[0, :NM]))
    Sm, Stm = [wide(s)._replace(xref=jnp.tile(jnp.r_[xm[:NO], xm[13]], (T, 1))) for s in (S, St)]; F0 = run_m('ART', Sm, um, xm, z9, f0, k, G0._replace(**OFF))['F'][-1]; Sm = Sm._replace(F=jnp.tile(jnp.log(F0), (T, 1)))
    for law in ('ART', 'TD', 'DIVA', 'SFC'):
        for nm in ('position', 'muscle'):
            s = (St, Stm) if law in ('TD', 'SFC') else (S, Sm); a, b = [run(law, s[0], up, x0, z, q, k) if nm == 'position' else run_m(law, s[1], um, xm, z9, q, k) for q in (f0, fs)]; Fa, Fb = np.array(a['F'][:, 0]), np.array(b['F'][:, 0]); r = (Fa - Fb) / Fa / .25 * 100; lat = np.where(r > 2)[0]; d = np.array(b['x'] - a['x'])[-1, :8]; out[f'{law} {nm}'] = dict(pct_300ms=r[on + 60], pct_900ms=r[-1], latency_ms=None if not len(lat) else int((lat[0] - on) * 5), move_cm=r3(d), curve=r3(r)); print(law, nm, {q: v for q, v in out[f'{law} {nm}'].items() if q != 'curve'}, flush=True)
    save('shift', out)
def adapt():
    """Shift of F1 by 25% on every trial of /ɛ/, 40 trials, a tenth of the feedback command stored per trial. Then the stored change is added in other vowels."""
    S, _, x0, T = steady(); z = jnp.zeros((T, 13)); z9 = jnp.zeros((T, M.NQ)); f0 = jnp.zeros(T); f = f0 + .25; out = {}; xm, um = settle(S, x0, T); up = jnp.tile(x0[:NO], (T, 1)); Sm = wide(S)._replace(xref=jnp.tile(jnp.r_[xm[:NO], xm[13]], (T, 1))); F0 = run_m('ART', Sm, um, xm, z9, f0, k, G0._replace(**OFF))['F'][-1]; Sm = Sm._replace(F=jnp.tile(jnp.log(F0), (T, 1)))
    st = lambda v, L: jnp.concatenate([v[L:], jnp.tile(v[-1:], (L, 1))])
    for nm in ('position', 'muscle'):
        u = um if nm == 'muscle' else up; go = (lambda u, q, g=G0: run_m('DIVA', Sm, u, xm, z9, q, k, g)) if nm == 'muscle' else (lambda u, q, g=G0: run('DIVA', S, u, x0, z, q, k, g)); b = float(go(u, f0, G0._replace(**OFF))['F'][120, 0]); c = []; L = DA + (LAG_M if nm == 'muscle' else LAG)
        for i in range(40): o = go(u, f); u = u + .1 * (st(o['fa'], L) + o['fb']); u = jnp.clip(u, LOc, HIc) if nm == 'muscle' else u; c.append((b - float(go(u, f0, G0._replace(**OFF))['F'][120, 0])) / b / .25 * 100)
        d = (u - (um if nm == 'muscle' else up))[120]; tr = {}
        for v in ('E', 'I', 'ae', 'a', 'i', 'U', 'u'):
            s, _, x, _ = steady(v)
            if nm == 'muscle': xv, uv = settle(s, x, T); g = lambda q: float(run_m('DIVA', wide(s), q, xv, z9, f0, k, G0._replace(**OFF))['F'][200, 0]); q = g(jnp.clip(uv + d, LOc, HIc)); p = g(uv)
            else: g = lambda q: float(run('DIVA', s, q, x, z, f0, k, G0._replace(**OFF))['F'][200, 0]); uv = jnp.tile(x[:NO], (T, 1)); q, p = g(uv + d), g(uv)
            tr[v] = round((p - q) / p / .25 * 100, 1)
        out[nm] = dict(trial_1=c[0], trial_10=c[9], trial_40=c[-1], transfer_pct=tr, transfer_ratio={v: round(q / tr['E'], 2) for v, q in tr.items()}, stored=dict(zip(M.SH, r3(d[:NM]))) if nm == 'muscle' else dict(zip(NAMES, r3(d)))); print(nm, out[nm], flush=True)
    save('adapt', out)
def load():
    """1 N pull down on the jaw, in /p/ and in the vowel, for muscle commands with three levels of co-contraction and feedback on or off."""
    out = {}
    for c, where in (('p', 'closing'), ('t', 'closing'), ('p', 'vowel')):
        S, St, e = cv(c, 'E'); T = e['T']; f = jnp.zeros(T); z = jnp.zeros((T, M.NQ)); on = e['clo'] - 12 if where == 'closing' else e['rel'] + 30; ld = z.at[on:on + 40, 0].set(1.); w = slice(e['clo'] + 6, e['rel'] - 2) if where == 'closing' else slice(on + 20, on + 40); x0 = jnp.array(e['x0']); S0 = S
        for co in (.02, .10, .25):
            u, S2, h = learn_m(S0, jnp.tile(posture_cmd(y11(x0), co), (T, 1)), x0, n=60); eff = float((np.array(u[:, :10]) ** 2).sum(1).mean()); J = PLACE[c]
            for nm, g in (('feedback on', G0), ('feedback off', G0._replace(**OFF))):
                n, p = [run_m('DIVA', S2, u, x0, q, f, k, g) for q in (z, ld)]; d = np.array(p['y'] - n['y']); ul = d[on:on + 40, 5]; q = dict(jaw=d[on:on + 40, 0].max(), jaw_20ms=d[on + 4, 0], upper_lip_40ms=ul[8], upper_lip=d[w, 5].mean(), lower_lip=d[w, 6].mean(), closed_ms=int((np.array(p['c'])[w, J] < 0).sum() * 5), closed_ms_free=int((np.array(n['c'])[w, J] < 0).sum() * 5), effort=eff, ring=float(np.array(n['act'])[on:on + 8, 11:13].mean())); out[f'{c} {where} co {co} {nm}'] = q; print(c, where, co, nm, {a: round(float(b), 3) for a, b in q.items()}, flush=True)
    save('load', out)
def spread():
    """How far 3 mm of corner spreading moves the formants, and what 27 vowels say about it when the traced shape is given."""
    from control.forward import truth; J = jax.jit(truth); out = {}
    for v in ('i', 'I', 'E', 'ae', 'a', 'U', 'u'): x = jnp.array(posture(v)); a, b = [np.array(J(jnp.r_[x, s]))[:3] for s in (0., .3)]; out[v] = (100 * np.expm1(b - a)).round(1).tolist()
    print('formant change (%) for 3 mm of spreading', out); save('spread', out)
if __name__ == '__main__': a = sys.argv[1:]; film(int(a[1]), int(a[2]), [int(q) for q in a[3].split(',')] if len(a) > 3 else None) if a[0] == 'film' else dict(join=join, shift=shift, adapt=adapt, load=load, spread=spread)[a[0]]()
