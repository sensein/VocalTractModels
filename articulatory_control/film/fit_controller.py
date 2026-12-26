"""Train the controller on the film: 26 items (schwa-C-V(C) and hVC).

Targets: traced postures with their uncertainty (somatosensory regions), formant tracks
of the sound track (auditory regions), and closures timed from the sound. The feedforward
command starts from a schwa posture and is learned from feedback, as in DIVA.
`audio` mode gives the learner no postures at all."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.fit_geometry import LIP0; from control.utter import *; from film.audio import load, lpc_formants
FT = np.load(f'{DATA}/features.npz'); LAG_S = np.load('results/sync.npz')['lag']; EV = json.load(open('results/film_events.json')); TT = 230
sm = lambda v: np.convolve(np.pad(v, 1, mode='edge'), [.25, .5, .25], 'valid')
up = sm(FT['up']); up0 = np.median(up); gap = np.maximum(sm(FT['gap']) - LIP0, -.15)
FX = np.zeros((len(up), NO)); FX[:, 0] = sm(FT['jaw']); FX[:, 1] = sm(FT['tb'][:, 0]); FX[:, 2] = sm(FT['tb'][:, 1]); FX[:, 5] = np.clip(up0 - up, -.3, .5); FX[:, 6] = .35 + FX[:, 0] - FX[:, 5] - gap; FX[:, 3] = sm(FT['tip'][:, 0]); FX[:, 4] = sm(FT['tip'][:, 1]); FX[:, 7] = np.clip(.1 + .5 * (sm(FT['lip_front']) - .85 + sm(FT['lip_front_up']) - 1.42), 0, 1.15); FX[:, 9] = np.clip(sm(FT['larynx']), -.95, .75)
OBS = [0, 1, 2, 3, 4, 5, 6, 9, 7]; TOL = np.array([.05, .12, .12, .15, .15, .08, .08, .15, .05, .12])          # lip protrusion: mean of the front edges of both lips, .1 at the median of the vowels
Y, FS = load()
def spec(e, lag, use_posture=True):
    n = e['item'].replace("'", ''); cvc = n[1] != 'ə'; C = n[-1] if cvc else n[2]
    t0 = ((e['v_on'] - 150) if cvc else (e.get('schwa', [e['v_on']])[0] - 120)) * .001; t = t0 + np.arange(TT) * DT
    F = np.zeros((TT, 3)); wF = np.zeros(TT)
    vo = np.zeros(TT, bool)
    for a, b in e['voiced']: vo |= (t > a * .001 + .015) & (t < b * .001 - .02)
    for i in np.where(vo)[0]:
        f = lpc_formants(Y, FS, t[i])
        if len(f) >= 3 and 220 < f[0] < 900 and 750 < f[1] < 2500 and 1900 < f[2] < 3400: F[i] = f[:3]; wF[i] = 1
    ok = np.where(wF > 0)[0]
    for j in range(3):
        v = F[ok, j]; v = np.array([np.median(v[max(0, k - 3):k + 4]) for k in range(len(v))]); F[:, j] = np.interp(np.arange(TT), ok, np.log(v))
    if cvc: clo, rel = e['clo2'] * .001, e['burst2'] * .001
    elif C == 'n': clo, rel = e['nc'] * .001, e['nr'] * .001
    elif C == 'z': clo, rel = e['con'] * .001, e['v_on'] * .001 - .01
    elif C == 's': clo, rel = e['con'] * .001, e['v_on'] * .001 - .02
    else: clo, rel = e['clo'] * .001, e['burst'] * .001
    ic, ir = int((clo - t0) / DT), int((rel - t0) / DT); ci = np.zeros((TT, 4)); wc = np.zeros((TT, 4)); j = PLACE[C]; ci[ic - 1:ir, j] = .06 if C in 'sz' else -.2; wc[ic - 1:ir, j] = 1; wF[ic - 3:ir + 2] = 0
    lar = np.tile([0., .045, 110., 7.], (TT, 1)); lar[:6, 3] = 4.; vend = int((e['v_off'] * .001 - t0) / DT)
    h = int((e['v_on'] if cvc else e.get('schwa', [e['v_on']])[0]) * .001 / DT - t0 / DT); lar[:max(h - 6, 1), 1] = .2     # h
    if C in 'ptks': vot = (e['v_on'] * .001 - rel) if not cvc else .12; w = int((vot + .055) / DT); a = ir - int(.055 / DT); q = np.arange(w); lar[a:a + w, 1] = np.maximum(lar[a:a + w, 1], .045 + .2 * np.sin(np.pi * (q[:len(lar[a:a + w])] + .5) / w))
    if C == 'n' or n.endswith('n'):
        a, b = (ic - 8, ir) if C == 'n' else (int((e['nc'] * .001 - t0) / DT) - 15, vend + 10); lar[a:b, 0] = .5
        if n.endswith('n'): nc = max(int((e['nc'] * .001 - t0) / DT), 0); ci[nc:vend, 1] = -.2; wc[nc:vend, 1] = 1; wc[nc:vend, 0] = 0; wF[nc - 6:] = 0
    lar[vend + 4:, 3] = np.maximum(7. - np.arange(TT - vend - 4) * .5, 0) if vend + 4 < TT else 0
    x = np.stack([np.interp(t - lag, FT['t'], FX[:, m]) for m in range(NO)], 1); x = np.clip(x, LO[:NO] + .02, HI[:NO] - .02); x[:, 8] = 0; J = jnp.array
    x0 = np.array(NEUTRAL); x0[:NO] = posture('@'); x0[OBS] = x[0, OBS] if use_posture else x0[OBS]; x0[12] = 4.
    tol = np.array(TOL if use_posture else np.full(NO, 9.))
    if C == 'k' and use_posture: tol[2] = .5            # the arc tracker underestimates the raised dorsum in velar closures
    return Spec(J(F), J(wF), J([.02, .02, .06]), J(ci), J(wc), J(lar), J(x), J(tol)), J(x0), dict(t0=t0, ic=ic, ir=ir, vend=vend, C=C, name=e['item'], lag=float(lag), x=x)
if __name__ == '__main__':
    mode = sys.argv[1]; k = jax.random.PRNGKey(0); z = jnp.zeros((TT, 13)); f = jnp.zeros(TT); res = []; store = {}; G = G0._replace(som=.04)
    for e, l in list(zip(EV, LAG_S))[:26]:
        S, x0, m = spec(e, l, mode == 'film'); u, S2, h = learn_ff(S, jnp.tile(x0[:NO], (TT, 1)), x0, n=60, film=(mode == 'film'), g=G)
        o = run('DIVA', S2, u, x0, z, f, k, G); off = run('DIVA', S2, u, x0, z, f, k, G._replace(aud=0., som=0., tac=0.)); w = slice(20, m['vend'])
        d = lambda q: np.sqrt(((np.array(q['x'])[w][:, OBS] - m['x'][w][:, OBS]) ** 2).mean(0)); q, qo = score(S, o), score(S, off); v = np.array(o['voi']); on = np.where(v[m['ir'] + 1:] > .5)[0]
        c_ = float(np.array(o['c'])[m['ic'] + 5:m['ir'] - 1, PLACE[m['C']]].min()); r = dict(item=e['item'], rms=d(o).tolist(), rms_ff=d(off).tolist(), F=q['F'].tolist(), F_ff=qo['F'].tolist(), con=c_, VOT_model=int((on[0] + 1) * 5) if len(on) else None, VOT_film=e.get('VOT'))
        res.append(r); store[e['item']] = dict(x=np.array(off['x']), xfb=np.array(o['x']), film=m['x'], u=np.array(u), F=np.array(off['F']), Ft=np.exp(np.array(S.F)), wF=np.array(S.wF), av=np.array(off['av']), af=np.array(off['af']), ah=np.array(off['ah']), m=np.array(off['m']), t0=m['t0'], lag=m['lag'], vend=m['vend'], p=np.array(off['p']))
        print(r['item'], 'posture rms cm', np.round(r['rms'], 2), 'F %', np.round(r['F'], 1), 'ff only F', np.round(r['F_ff'], 1), 'con %.2f' % c_, 'VOT', r['VOT_model'], r['VOT_film'], flush=True)
    A = lambda n: np.array([r[n] for r in res]); nm = [NAMES[i] for i in OBS]
    print('MEDIAN posture rms cm', dict(zip(nm, np.median(A('rms'), 0).round(3))), 'feedforward alone', np.median(A('rms_ff'), 0).round(3), 'formants %', np.median(A('F'), 0).round(1), np.median(A('F_ff'), 0).round(1))
    print('film sd cm', dict(zip(nm, np.concatenate([s['film'][20:s['vend'], OBS] for s in store.values()]).std(0).round(2))))
    json.dump(res, open(f'results/film_fit_{mode}.json', 'w'), default=float); pickle.dump(store, open(f'{DATA}/fit_{mode}.pkl', 'wb'))
