"""Train the DIVA controller on the two sentences (posture, formants, closures from the film)."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.sentences import *
from film.lags import Lag
LAGS = (Lag(47.12, .040, 50.79, -.020), Lag(52.16, -.065, 55.40, -.140))      # film/lag_drift.py; one value each before (-.018, -.050)
def fit(si, mode='film', n=80, uff0=None, G=G0._replace(som=.04)):
    S, x0, m = sent_spec(si, LAGS[si], mode == 'film'); T = m['T']; z = jnp.zeros((T, 13)); f = jnp.zeros(T); k = jax.random.PRNGKey(0)
    u, S2, h = learn_ff(S, jnp.tile(x0[:NO], (T, 1)) if uff0 is None else jnp.array(uff0), x0, n=n, film=(mode == 'film'), g=G, decay=20.)
    off = run('DIVA', S2, u, x0, z, f, k, G._replace(aud=0., som=0., tac=0.)); return S, x0, m, u, h, off
def report(S, m, o):
    w = slice(24, m['vend']); d = np.sqrt(((np.array(o['x'])[w][:, OBS] - m['x'][w][:, OBS]) ** 2).mean(0)); q = score(S, o); cl = []
    wc = np.array(S.wc); c = np.array(o['c']); t0 = m['t0']; voi = np.array(o['voi'])
    for p, a, b in m['seg']:
        if p in ('p', 't', 'k', 'b', 'd', 'g', 'n'): i0, i1 = int((a - t0) / DT), int((b - t0) / DT); cl.append((p, round(float(c[i0:i1, PL[p]].min()), 2)))
    return d, q['F'], cl
if __name__ == '__main__':
    si, mode = int(sys.argv[1]), sys.argv[2]; import time; tt = time.time(); S, x0, m, u, h, off = fit(si, mode); d, F, cl = report(S, m, off)
    print('sentence', si + 1, mode, 'T', m['T'], 'time %.0f' % (time.time() - tt), 'feedforward alone: rms cm', dict(zip([NAMES[i] for i in OBS], d.round(3).tolist())), 'F %', F.round(1), 'film sd', m['x'][24:m['vend']][:, OBS].std(0).round(2)); print('closures', cl); print([h[i]['F'].round(1).tolist() for i in (0, 5, 20, 40, 79)])
    st = {q: np.array(off[q]) for q in ('x', 'F', 'av', 'af', 'ah', 'm', 'p', 'voi', 'ug', 'uc', 'c')}; st.update(film=m['x'], u=np.array(u), Ft=np.exp(np.array(S.F)), wF=np.array(S.wF), t0=m['t0'], lag=m['lag'], vend=m['vend'], ph=m['ph'], seg=m['seg'], x0=np.array(x0)); pickle.dump(st, open(f'{DATA}/sent{si}_{mode}.pkl', 'wb'))
