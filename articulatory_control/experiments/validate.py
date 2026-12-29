"""Validation on synthetic targets with known answers.
A synthetic talker with random vowel postures produces schwa-C-V items. The DIVA controller hears only the formants and
is told only the place of closure. Known answers: formants, closure, voicing, and the talker's articulation."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from control.utter import *
import control.utter as U
rng = np.random.default_rng(3); out = []; k = jax.random.PRNGKey(0); talk = []
while len(talk) < 15:
    x = np.clip(NEUTRAL[:NO] + rng.normal(size=NO) * SCALE[:NO] * [.8, 1, 1, .6, .6, .6, .6, .6, 0, .5], LO[:NO], HI[:NO]); z = np.array(zout(jnp.array(x)))
    F = np.exp(z[:3]);
    if z[3:].min() > .3 and 270 < F[0] < 750 and F[1] - F[0] > 350: talk.append(x)
for i, xt in enumerate(talk):
    c = 'ptkbdg'[i % 6]; F = np.exp(np.array(U.zout(jnp.array(xt)))[:3]); Ft = np.array(jnp.exp(jnp.log(formants_from_area(*area_function(jnp.concatenate([jnp.array(xt), jnp.array(NEUTRAL[NO:])]), KNS)))))
    U.F_KNS['syn'] = tuple(Ft); U.posture.cache_clear(); S, St, e = cv(c, 'syn'); z = jnp.zeros((e['T'], 13)); f = jnp.zeros(e['T'])
    u, S2, h = learn_ff(S, jnp.tile(e['x0'][:NO], (e['T'], 1)), e['x0'], n=60); o = run('DIVA', S2, u, e['x0'], z, f, k); q = score(S2, o); off = run('DIVA', S2, u, e['x0'], z, f, k, G0._replace(aud=0., som=0., tac=0.)); qo = score(S2, off)
    t = e['rel'] + 45; xr = np.array(o['x'][t, :NO]); dz = np.array(o['c'][t]) - np.array(constrictions(jnp.concatenate([jnp.array(xt), jnp.zeros(3)]), KNS))
    ntr = next((j for j, a in enumerate(h) if a['ready']), None)
    out.append(dict(c=c, F_err=q['F'].tolist(), F_err_ff_only=qo['F'].tolist(), closed=q['Ac'] < .003, closed_ff=qo['Ac'] < .003, trials=ntr, art_err=(np.abs(xr - xt) / SCALE[:NO]).tolist(), con_err=np.abs(dz).tolist()))
    print(c, 'F err %', np.round(q['F'], 1), 'ff only', np.round(qo['F'], 1), 'closed', q['Ac'] < .003, qo['Ac'] < .003, 'trials to criterion', ntr, flush=True)
A = lambda k: np.array([r[k] for r in out], float)
print('median formant error %', np.median(A('F_err'), 0).round(1), 'feedforward alone', np.median(A('F_err_ff_only'), 0).round(1), 'closures', A('closed').mean(), A('closed_ff').mean(), 'trials', np.nanmedian([r['trials'] or np.nan for r in out]))
print('articulator error in units of its range:', dict(zip(NAMES[:NO], np.median(A('art_err'), 0).round(2))), 'constriction error cm', np.median(A('con_err'), 0).round(2))
json.dump(out, open('results/validation.json', 'w'), default=float)
