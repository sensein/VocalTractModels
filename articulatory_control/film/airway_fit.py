"""Airway of the deformable tongue: a linear correction per gridline (from the frames of the items) and six acoustic constants, set on the vowels of the items and
tested on vowels kept out and on the sentences. Uses the solved mesh shapes and the traced contour. Writes results/airway.npz and results/airway.json."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.shared_tongue import *; from film.traced_shapes import all_shapes, vowels; from vt.airway import *; from scipy.optimize import least_squares
W, y0, g, fr, side = all_shapes(); W[:, N_PH:N_PH + N_POL] += json.load(open('results/traced_shapes.json'))['q'][6] * side          # part of the room beside the hanging velum counts, as in film/traced_shapes.py
T_ = (np.arange(len(LINE)) + 48) / FPS; YF = np.stack([np.interp(T_, FT['t'], FX[:, m]) for m in range(NO)], 1); LHF = y0[:len(LINE)] - KNS.glottis_y - KNS.epi_len; n = np.arange(len(LINE)); FR0 = np.median(fr)
if __name__ == '__main__':
    lv = jax.jit(jax.vmap(lambda P, a, b: lines(P, a, b))); C = np.array(lv(jnp.array(cm(LINE)[:, :40]), jnp.array(y0[:len(LINE)]), jnp.array(YF[:, 0]))); D = W[:len(LINE), :NG] - C; it = (n > 70) & (n < 1355); st = (n >= 1355) & (n < 1660); print('widths from the contour against the traced airway, median offset', np.median(D[it], 0).round(2)); tips = cm(LINE)[:, 39]; FE = np.array(jax.vmap(feats)(jnp.array(C), jnp.array(tips), jnp.array(YF[:, 0]), jnp.array(LHF))); lo_, hi_ = np.percentile(FE[it], [1, 99], axis=0); lo_[0], hi_[0] = 1, 1; FC = np.clip(FE, lo_, hi_); B = np.zeros((NG, 10))
    for l in range(NG):
        Z = np.c_[FC, np.clip(C[:, l], -.3, 3.)]; w8 = np.ones(it.sum())
        for _ in range(8): z = Z[it] * w8[:, None]; B[l] = np.linalg.solve(Z[it].T @ z + np.diag([.01] + [8.] * 9), z.T @ D[it, l]); w8 = 1 / np.maximum(abs(D[it, l] - Z[it] @ B[l]) / .1, 1)
    J_ = lambda v: jnp.array(v); mend_ = jax.jit(jax.vmap(lambda w, tp, a, h: mend(w, tp, a, h, J_(B), J_(lo_), J_(hi_)))); CM = np.array(mend_(J_(C), J_(tips), J_(YF[:, 0]), J_(LHF))); r = W[:len(LINE), :NG] - CM; print('left, mm: items', np.percentile(10 * abs(r[it]), [50, 90]).round(2), 'sentences', np.percentile(10 * abs(r[st]), [50, 90]).round(2)); print('by line, sentences 90%', np.percentile(10 * abs(r[st]), 90, axis=0).round(1))
    m = make(); K, X, A = starts(); top = np.array(m.top); M0 = lv(jnp.array(X[:, top]), jnp.array(y0[K]), jnp.array(YF[K, 0])); M_ = np.array(mend_(M0, J_(X[:, top[-1]]), J_(YF[K, 0]), J_(LHF[K]))); d = M_ - CM[K]; print('mesh against contour widths, mm, median and 90%', np.percentile(10 * abs(d), [50, 90]).round(2))
    # acoustic constants: vowels of the items
    E = vowels(); F = np.array([e['F'] for e in E]); F[F[:, 2] > 3200, 2] = np.nan; kv = np.array([np.argmin(abs(T_ - e['t_v'] * .001 + e['lag'])) for e in E]); av = lambda v: np.mean([v[kv + q] for q in (-1, 0, 1)], 0); near = np.array([np.abs(K - k).argmin() for k in kv]); print('mesh solved within frames', np.abs(K[near] - kv).max())
    def model(Wt, yy, gap_, pr): return jax.jit(lambda q: jax.vmap(lambda w, y, gg, p: formants_from_area(*areas(jnp.concatenate([w, jnp.full(N_LIP, gg)]), y + q[0], jnp.maximum(p * q[5], .3 - q[4]), KNS._replace(epi_area=q[1], ph_b=q[2], oral_b=q[3], lip_len=q[4]))))(jnp.array(Wt), jnp.array(yy), jnp.array(gap_), jnp.array(pr)))
    q0 = np.array([0., .5, 1., 1., .8, .5]); sd = np.array([.4, .15, .15, .2, .3, .5]); lo, hi = [-1.2, .2, .5, .5, .2, -.5], [1.2, 1.2, 1.8, 1.8, 2.2, 1.5]; out = {}; idx = np.arange(len(E)); med = lambda e: (100 * np.nanmedian(abs(e), 0)).round(1).tolist()
    for nm, Wt in (('traced contour', av(CM)), ('mesh', M_[near]), ('traced airway', av(W[:len(LINE), :NG]))):
        print('check', med(np.array(model(Wt, av(y0), np.maximum(av(g), .02), av(fr) - FR0)(np.array([-.822,.666,.969,.841,.69,.569])))/F-1), av(g).round(2)[:5])
        P = model(Wt, av(y0), np.maximum(av(g), .02), av(fr) - FR0); H = []
        for h in (0, 1, 2):
            tr = idx % 2 == h if h < 2 else idx >= 0; q = least_squares(lambda q: np.r_[np.nan_to_num(np.log(np.array(P(q))[tr] / F[tr]) * [1, 1, .5]).ravel() * 12, (q - q0) / sd * .35], q0, diff_step=1e-3, max_nfev=20, bounds=(lo, hi)).x; e = np.array(P(q)) / F - 1; H.append(np.where(tr[:, None], np.nan, e)) if h < 2 else None
        out[nm] = dict(q=q.round(3).tolist(), fit=med(e), held_out=med(np.nanmean(H, 0)))
        # sentences: every step with a formant measurement
        R = []
        for si in (0, 1):
            c = case([s for s in SEG[si]], LAGS[si], f'sentence {si + 1}'); t = c['t0'] + np.arange(c['n']) * DT; i = np.where(c['wF'][:c['n']] > 0)[0]; k = np.round((t[i] - np.array([float(LAGS[si].at(x)) if hasattr(LAGS[si], 'at') else float(np.interp(0, [0], [0])) for x in t[i]])) * FPS).astype(int) - 48 if hasattr(LAGS[si], 'at') else np.round((t[i] - LAGS[si]) * FPS).astype(int) - 48; k = np.clip(k, 0, len(LINE) - 1); kk = np.array([np.abs(K - q).argmin() for q in k]); W2 = {'mesh': M_[kk], 'traced contour': CM[k], 'traced airway': W[k][:, :NG]}[nm]; e = np.exp(np.log(np.array(model(W2, y0[k], np.maximum(g[k], .02), fr[k] - FR0)(q))) - c['F'][i]) - 1; ph = np.array([next((p for p, a, b in c['seg'] if a <= x < b), '#') for x in t[i]]); R.append(med(e)); print(nm, 'sentence', si + 1, len(i), 'steps', med(e), {p: med(e[ph == p]) for p in dict.fromkeys(ph)})
        out[nm]['sentences'] = R; print(nm, out[nm])
    json.dump(out, open('results/airway.json', 'w'), indent=1); np.savez('results/airway.npz', B=B, lo=lo_, hi=hi_, q=np.array(out['mesh']['q']), front=FR0)
