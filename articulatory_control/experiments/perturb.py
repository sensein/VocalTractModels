"""E1 to E4: perturbations of the four controllers (predictions in PREDICTIONS.md)."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from control.utter import *
k = jax.random.PRNGKey(0); R = {}; np.set_printoptions(precision=3, suppress=True, linewidth=160)
def vowel(v='E', T=240):
    S, St, e = cv('d', v); f = lambda a, i: jnp.tile(a[i][None], (T,) + (1,) * (a.ndim - 1)); i = e['T'] - 5
    def mk(s): return s._replace(F=f(s.F, i), wF=jnp.ones(T), c=f(s.c, i), wc=f(s.wc, i) * (1. if s is St else 0.), lar=f(s.lar, i), xref=f(s.xref, i))
    x0 = np.array(e['x0']); x0[:NO] = posture(v); x0[12] = 8.; return mk(S), mk(St), jnp.array(x0), T
which = sys.argv[1]      # E12 or E34
def e12():
    S, St, x0, T = vowel(); z = jnp.zeros((T, 13)); f0 = jnp.zeros(T); on = 60; fs = f0.at[on:].set(.25); uff = jnp.tile(jnp.array(posture('E')), (T, 1))
    def comp(m, s, g=G0, mask=0.):
        a, b = [np.array(run(m, s, uff, x0, z, q, k, g, mask=mask)['F'][:, 0]) for q in (f0, fs)]; r = (a - b) / a; lat = np.where(r > .005)[0]
        return r, (None if not len(lat) else (lat[0] - on) * DT * 1000)
    print('E1 unexpected +25% F1'); E1 = {}
    for m, s in (('ART', S), ('TD', St), ('DIVA', S), ('SFC', St)):
        r, l = comp(m, s); E1[m] = dict(comp_300ms=r[on + 60] / .25 * 100, comp_end=r[-1] / .25 * 100, latency_ms=l, curve=r.tolist()); print(m, 'compensation %% of shift at 300 ms %.1f, at 900 ms %.1f, latency ms' % (E1[m]['comp_300ms'], E1[m]['comp_end']), l)
    print('gain sweep, DIVA: som/aud -> compensation at 900 ms'); E1['sweep'] = [(q, comp('DIVA', S, G0._replace(som=q * G0.aud))[0][-1] / .25 * 100) for q in (0., .5, 1., 2., 4.)]; print(E1['sweep'])
    E1['sweep_sfc'] = [(q, comp('SFC', St, G0._replace(kest_s=q * G0.kest_a))[0][-1] / .25 * 100) for q in (0., .5, 1., 2., 4.)]; print('SFC: kS/kA', E1['sweep_sfc'])
    # --- E2 adaptation: learning rate 0.1 per trial, as fitted by Kearney et al. (2020), 40 trials on, 20 off
    def adapt(n_on=40, n_off=20, rate=.1, mask_probe=True):
        u = uff; out = []; fT = f0.at[:].set(.25)
        for i in range(n_on + n_off):
            fsh = fT if i < n_on else f0; o = run('DIVA', S, u, x0, z, fsh, k); fb = o['fb'] + o['fa']; pr = run('DIVA', S, u, x0, z, fsh, k, G0._replace(aud=0., som=0., tac=0.)); out.append((float(pr['F'][120, 0]), float(o['F'][120, 0])))
            L = DA + LAG; d = jnp.concatenate([o['fa'][L:], jnp.tile(o['fa'][-1:], (L, 1))]) + o['fb']; u = u + rate * d
        return np.array(out)
    A = adapt(); b = float(run('DIVA', S, uff, x0, z, f0, k)['F'][120, 0]); R['E2'] = ((b - A) / b / .25 * 100).tolist(); a = np.array(R['E2'])
    print('E2 DIVA feedforward-only compensation %%: trial 1 %.1f, trial 40 %.1f, first after removal %.1f, 20th after %.1f' % (a[0, 0], a[39, 0], a[40, 0], a[59, 0]))
    o = run('SFC', St, uff, x0, z, fs * 0 + .25, k); print('SFC early window', (b - float(o['F'][20, 0])) / b / .25 * 100)
    R['E1'] = E1
def e34():
    # --- E3 jaw load
    print('E3 downward jaw load '); E3 = {}
    for c, early, size in (('p', 60, .3), ('t', 60, .3), ('p', 60, .6), ('t', 60, .6), ('p', 140, .6)):
        S, St, e = cv(c, 'E'); T = e['T']; f = jnp.zeros(T); z = jnp.zeros((T, 13)); a, b = e['clo'] - early // 5, e['rel'] + 4; ld = z.at[a:b, 0].set(size * OMEGA[0] ** 2); u, S2, h = learn_ff(S, jnp.tile(e['x0'][:NO], (T, 1)), e['x0'])
        for m, s, uu in (('ART', S, e['art']), ('TD', St, e['art']), ('DIVA', S2, u), ('SFC', St, e['art'])):
            n, p = [run(m, s, uu, e['x0'], q, f, k) for q in (z, ld)]; d = np.array(p['x'] - n['x'])[:, :NO]; w = slice(e['clo'] + 6, e['rel'] - 2); j = PLACE[c]
            dUL = d[a:b, 5]; l = np.where(np.abs(dUL) > .01)[0]; r = dict(jaw=d[a:b, 0].max(), UL=d[w, 5].max(), LL=d[w, 6].max(), TTy=d[w, 4].max(), closed_ms=int((np.array(p['c'])[w, j] < 0).sum() * 5), closed_ms_free=int((np.array(n['c'])[w, j] < 0).sum() * 5), peak_p=float(np.array(p['p']).max()), peak_p_free=float(np.array(n['p']).max()), UL_latency=None if not len(l) else int(l[0] * 5))
            E3[f'{c} {early} {size} {m}'] = r; print(c, 'load', size, 'cm', early, 'ms before', m, {q: (round(float(v), 2) if v is not None else None) for q, v in r.items()}, flush=True)
    R['E3'] = E3
    # --- E4 masking
    S, St, e = cv('t', 'E'); T = e['T']; f = jnp.zeros(T); z = jnp.zeros((T, 13)); u, S2, h = learn_ff(S, jnp.tile(e['x0'][:NO], (T, 1)), e['x0'])
    print('E4 DIVA after learning: normal', score(S2, run('DIVA', S2, u, e['x0'], z, f, k)), 'masked', score(S2, run('DIVA', S2, u, e['x0'], z, f, k, mask=1.)), 'no feedforward', score(S2, run('DIVA', S2, u, e['x0'], z, f, k, G0._replace(ff=0.))))
dict(E12=e12, E34=e34)[which](); json.dump(R, open(f'results/perturb_{which}.json', 'w'), default=float)
