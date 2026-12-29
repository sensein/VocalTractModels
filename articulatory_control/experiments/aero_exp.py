"""E5: voice onset, closure voicing, and pressure from the plant alone, against the film's sound track."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from control.utter import *
k = jax.random.PRNGKey(0)
def meas(c, v='E', **kw):
    S, St, e = cv(c, v, **kw); T = e['T']; o = run('SFC', St, e['art'], e['x0'], jnp.zeros((T, 13)), jnp.zeros(T), k); j = PLACE[c]; Ac = np.array(o['Ac']); voi = np.array(o['voi']); cl = np.where(Ac < .004)[0]
    if not len(cl): return None
    r = cl[-1] + 1; on = np.where(voi[r:] > .5)[0]; pv = int(voi[cl[0]:r].sum() * 5); m = np.array(o['uc'])[r:r + 20].max()
    return dict(VOT=int(on[0] * 5) if len(on) else None, closure_ms=int(len(cl) * 5), voiced_ms=pv, p_peak=round(float(np.array(o['p']).max()), 1), dA_rel=round(float((Ac[r + 2] - Ac[r]) / .010), 0), flow=round(float(m)))
R = {}
for c in 'ptkbdg': R[c] = meas(c); print(c, R[c])
print('subglottal pressure (cm H2O) -> /p/ VOT, /b/ closure voicing')
for ps in (5., 6.5, 8., 10.): a, b = meas('p', ps=ps), meas('b', ps=ps); R[f'ps{ps}'] = (a['VOT'], b['voiced_ms'], b['closure_ms']); print(ps, a['VOT'], b['voiced_ms'], 'of', b['closure_ms'])
print('glottal gesture duration (ms) -> VOT p, t, k')
for d in (.10, .15, .20, .25): R[f'ga{d}'] = [meas(c, ga_dur=d)['VOT'] for c in 'ptk']; print(int(d * 1000), R[f'ga{d}'])
E = json.load(open('results/film_events.json')); 
for c in 'ptkd': v = [e['VOT'] for e in E if e['item'][3:4] == c and 'VOT' in e and e['VOT'] < 120]; print('film', c, 'VOT', v, 'mean', np.mean(v).round() if v else None); R['film_' + c] = v
json.dump(R, open('results/aero.json', 'w'), default=float)
