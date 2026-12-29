"""Lung pressure and cricothyroid activation from the film's sound.

The recorded F0 and the strength of the glottal source (recorded level less what the fitted vocal tract adds) are two numbers per
frame; the vocal fold model turns lung pressure and cricothyroid activation into the same two numbers. Inverting it gives both
control signals up to one constant, the recording gain, set so that the median pressure in vowels is 7 cm H2O."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.compare_sound import *; from vt.folds import steady, Larynx, posture; from multiprocessing import get_context; import jax, jax.numpy as jnp
SPK = dict(kt=.5, muc=2500., mub=5000., L0=1.8); TA, LC = .2, .6
CT = np.linspace(0, .6, 25); PS = np.array([2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 9, 10, 12, 14.])
def cell(a): r = steady(a[0], TA, LC, a[1], Larynx(**SPK), dur=.4); return r['f0'], r['mfdr'], r['ug']
def table():
    p = pathlib.Path('results/fold_table.npz')
    if not p.exists():
        with get_context('spawn').Pool(4) as pool: Q = np.array(pool.map(cell, [(c, p_) for c in CT for p_ in PS], chunksize=8)).reshape(len(CT), len(PS), 3)
        np.savez(p, CT=CT, PS=PS, f0=Q[..., 0], mfdr=Q[..., 1], ug=Q[..., 2], **SPK, TA=TA, LC=LC)
    return np.load(p)
def sentences(): return [dict(pickle.load(open(f'{DATA}/opt_sent{i}_film.pkl', 'rb')), name=f'sentence {i + 1}') for i in (0, 1)]
def observe(q):
    """F0 and source level (dB) per frame, with the frames where both can be read."""
    T = cut(q); f0 = f0s(q, T); av = np.where(q['av'][:T] > .02, 1., 0.); z = np.zeros(T); s = synth(q['x'][:T], av, z, z, q['m'][:T], f0, {**P0, 'rd': .8, 'rd_soft': 0., 'asp': 0., 'asp_v': 0., 'fric': 0.})
    r = ref(q['t0'], len(s)); e = lambda y: 10 * np.log10(np.convolve(y ** 2, np.hanning(480) / 240, 'same')[::80][:T] + 1e-10); er, es = e(r), e(s); nz = 10 * np.log10((ref(45.6, FS) ** 2).mean())
    ok = (av > 0) & (np.convolve(av, np.ones(7), 'same') > 6) & (q['m'][:T].min(1) > .06) & (er > nz + 14) & (es > es.max() - 30) & (q['x'][:T, 10] < .055); ok[q['vend']:] = False
    return dict(name=q['name'], f0=f0, lev=er - es, ok=ok, T=T, vend=q['vend'])
def interp(tab, c, p):
    i = jnp.clip((c - CT[0]) / (CT[1] - CT[0]), 0, len(CT) - 1.001); a = i.astype(int); x = i - a; j = jnp.clip(jnp.searchsorted(jnp.array(PS), p) - 1, 0, len(PS) - 2); y = jnp.clip((p - jnp.array(PS)[j]) / (jnp.array(PS)[j + 1] - jnp.array(PS)[j]), 0, 1); t = jnp.array(tab); return (1 - x) * ((1 - y) * t[a, j] + y * t[a, j + 1]) + x * ((1 - y) * t[a + 1, j] + y * t[a + 1, j + 1])
def invert(O, tb, KN=6, n=900, slow=.3):
    """Smooth control signals (knots every 30 ms) for all utterances at once, one gain for the recording."""
    nT = max(o['T'] for o in O); pad = lambda k, v: np.stack([np.r_[o[k], np.full(nT - o['T'], v)] for o in O]); f0, lev, ok = pad('f0', 100.), pad('lev', 0.), pad('ok', 0.).astype(float); f0 = np.where(ok, f0, 100.); lev = np.where(ok, lev, 0.); C0 = np.median(lev[ok > 0]); lev = lev - C0
    lf = np.log(np.maximum(tb['f0'], 60.)); lm = 20 * np.log10(np.maximum(tb['mfdr'], 5e3)); lm = lm - np.interp(7, PS, lm[8]); nk = nT // KN + 2; tk = jnp.arange(nT) / KN; i0 = tk.astype(int); fr = tk - i0; up = lambda K: K[:, i0] * (1 - fr) + K[:, i0 + 1] * fr
    def sig(P): return .6 * jax.nn.sigmoid(up(P[0])), 2 + 11 * jax.nn.sigmoid(up(P[1]))
    def loss(P, C):
        c, p = sig(P); h = lambda r: jnp.sqrt(1 + r ** 2) - 1; ef = h((interp(lf, c, p) - jnp.log(f0)) / .02); el = h((interp(lm, c, p) + C - lev) / 1.5); med = (p * ok).sum() / ok.sum()
        return ((ef + el) * ok).sum() / ok.sum() + 5 * (med - 7) ** 2 + .3 * jnp.mean(jnp.diff(P[0], 2) ** 2) + slow * jnp.mean(jnp.diff(P[1], 2) ** 2) + .01 * jnp.mean((P[0] + 1) ** 2 + P[1] ** 2)
    P = jnp.zeros((2, len(O), nk)).at[0].set(-1.); C = jnp.array(0.); g = jax.jit(jax.value_and_grad(loss, (0, 1))); m = v = jnp.zeros_like(P); mc = vc = 0.
    for i in range(n):
        L, (G, Gc) = g(P, C); m = .9 * m + .1 * G; v = .99 * v + .01 * G * G; mc = .9 * mc + .1 * Gc; vc = .99 * vc + .01 * Gc ** 2; b1, b2 = 1 - .9 ** (i + 1), 1 - .99 ** (i + 1); lr = .08 * (.5 + .5 * np.cos(np.pi * i / n)) + .002; P = P - lr * m / b1 / (jnp.sqrt(v / b2) + 1e-9); C = C - lr * mc / b1 / (jnp.sqrt(vc / b2) + 1e-9)
    c, p = map(np.array, sig(P)); return c, p, np.exp(np.array(interp(lf, c, p))), np.array(interp(lm, c, p)) + float(C), lev, ok, float(L), (lf, lm, float(C))
if __name__ == '__main__':
    import time; t0 = time.time(); tb = table(); print('table', round(time.time() - t0, 1)); Q = items() + sentences();
    with get_context('spawn').Pool(4) as pool: O = pool.map(observe, Q, chunksize=2)
    print('observed', round(time.time() - t0, 1)); c, p, mf, ml, lev, ok, L, (lf, lm, C) = invert(O, tb); print('fit', round(time.time() - t0, 1), 'loss', round(L, 3)); W = ok > 0
    pickle.dump(dict(O=O, ct=c, ps=p, f0=mf, C=C), open(f'{DATA}/voice.pkl', 'wb')); f0 = np.stack([np.r_[o['f0'], np.full(c.shape[1] - o['T'], 100.)] for o in O]); print('F0 error Hz median', np.median(abs(mf - f0)[W]).round(2), 'level error dB', np.median(abs(ml - lev)[W]).round(2), 'pressure 5-95%', np.percentile(p[W], [5, 50, 95]).round(1), 'CT', np.percentile(c[W], [5, 50, 95]).round(2))
    R = []
    for i, o in enumerate(O):
        w = W[i]
        if w.sum() < 20: continue
        a = np.log(f0[i][w]); only_p = np.array(interp(lf, jnp.full(w.sum(), c[i][w].mean()), jnp.array(p[i][w]))); only_c = np.array(interp(lf, jnp.array(c[i][w]), jnp.full(w.sum(), p[i][w].mean()))); v = lambda q: float(1 - np.var(a - q) / np.var(a)); R.append(dict(name=o['name'], n=int(w.sum()), f0=[float(f0[i][w].min()), float(f0[i][w].max())], ps=[float(p[i][w].min()), float(p[i][w].max())], r2_pressure=v(only_p), r2_ct=v(only_c), slope_ps=float(np.polyfit(np.arange(len(p[i]))[w] * .005, p[i][w], 1)[0]), slope_f0=float(np.polyfit(np.arange(len(p[i]))[w] * .005, f0[i][w], 1)[0])))
    for r in R[-6:]: print({k: (np.round(v, 2).tolist() if not isinstance(v, str) else v) for k, v in r.items()})
    # the same with lung pressure allowed to change only slowly, as the chest wall does: what is then left for the larynx?
    c2, p2, mf2, ml2, *_ = invert(O, tb, slow=3e4); spd = lambda q: np.sqrt(np.mean([(np.diff(q[i][:o['T']][::20]) ** 2).mean() for i, o in enumerate(O)])); S = dict(f0_err_fast=float(np.median(abs(mf - f0)[W])), f0_err_slow=float(np.median(abs(mf2 - f0)[W])), level_err_fast=float(np.sqrt((((ml - lev)[W]) ** 2).mean())), level_err_slow=float(np.sqrt(((ml2 - lev)[W] ** 2).mean())), pressure_change_100ms_fast=float(spd(p)), pressure_change_100ms_slow=float(spd(p2))); print({k: round(v, 2) for k, v in S.items()}); json.dump(S, open('results/voice_slow.json', 'w'))
    dps = [[(tb['f0'][i, 9] - tb['f0'][i, 5]) / 4 for i in (0, 4, 8, 12)], [20 * np.log10(tb['mfdr'][8, 9] / tb['mfdr'][8, 2])]]; print('F0 rise per cm H2O at four CT levels', np.round(dps[0], 1), 'source level 3 to 9 cm H2O, dB', np.round(dps[1], 1))
    print('items: share of F0 variance from pressure alone, median', np.median([r['r2_pressure'] for r in R[:-2]]).round(2), 'from cricothyroid alone', np.median([r['r2_ct'] for r in R[:-2]]).round(2)); json.dump(R, open('results/voice_fit.json', 'w'), indent=0)
