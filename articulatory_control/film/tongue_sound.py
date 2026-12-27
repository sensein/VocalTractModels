"""Sound of the two sentences with the deformable tongue. The tongue comes from its muscle commands (film/regions.py), the lips and larynx height from the film, and breathing
pressure, glottis, velum, and cricothyroid from the earlier fits. Compared with the recording beside the earlier synthesis (rigid tongue, paths fitted to the film and to the formants).
tongue_sound.py 0|1 (sentence) | report"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); ARG = sys.argv[1:]; sys.argv = sys.argv[:1] + ['none']
from film.regions import *; from film.compare_sound import *; from film.voice_fit import sentences; from film.compare_sound import cut, ref, dist, render_folds; from vt.synth import PF; from vt.plant import orifices, aero_step; import soundfile as sf; from vt.geometry import N_POL, N_FR
FIT_ = dict(np.load('results/airway.npz'))
def airway(P, ja, lips, lh):
    """Areas and lengths of one step. Where the tongue is within 1 mm of the palate the airway counts as closed, because the network and the traced contour are no better than that."""
    from vt.airway import lines, mend, areas as _a
    y0 = KNS.glottis_y + lh + KNS.epi_len; w = mend(lines(P, y0, ja), P[-1], ja, lh, f4(FIT_['B']), f4(FIT_['lo']), f4(FIT_['hi'])); n0 = N_PH + N_POL; fr = w[n0 + 4:n0 + N_FR]; bo = w[N_PH + 3:n0 + 4]; q = FIT_['q']; sn = senses(P, ja, lips, lh); shut = lambda v, d: jnp.where((d < .1) & (jnp.arange(len(v)) == v.argmin()), -.05, v)
    w = w.at[n0 + 4:n0 + N_FR].set(shut(fr, sn[3])).at[N_PH + 3:n0 + 4].set(shut(bo, sn[5])); return _a(jnp.concatenate([w, jnp.full(N_LIP, jnp.where(lips[0] < .05, -.1, lips[0]))]), y0 + q[0], jnp.maximum(lips[1] * q[5], .3 - q[4]), KNS._replace(epi_area=q[1], ph_b=q[2], oral_b=q[3], lip_len=q[4]))
from vt.geometry import N_LIP
def sound(q, K, lag):
    """Everything from the commands: tongue, airway, airflow, and sound."""
    t = q['t0'] + np.arange(len(q['x'])) * DT; c = K['case']; tc = c['t0'] + np.arange(len(K['z'])) * DT; at = lambda v: np.stack([np.interp(t, tc, x) for x in np.asarray(v).T], 1); z, j, V = at(K['z']), at(K['j']), at(K['V']); lips, lh = extras(t, lag)
    A, Ls = jax.jit(jax.vmap(lambda z, j, l, h: airway(surface(z)[:NT], jaw(j), l, h)))(f4(z), f4(j), f4(lips), f4(lh)); Ac, m, vol, surf = jax.vmap(lambda a, l: orifices(a, l)[2:])(A, Ls); x = q['x']; dv = np.gradient(np.array(vol))
    def flow(s, i): Vw, p, voi = s; Ag, Ps, Ac, vp, sf_, d = i; Vw, p, voi, ug, uc, un = aero_step(Vw, p, voi, jnp.maximum(Ag, .01), Ps, Ac, vp, sf_, d); return (Vw, p, voi), (p, voi, ug, uc, un)
    _, (p, voi, ug, uc, un) = jax.lax.scan(flow, (0., 0., 0.), tuple(map(f4, (x[:, 10], x[:, 12], Ac, x[:, 8], surf, dv)))); p, voi, Ac = map(np.array, (p, voi, Ac)); d = x[:, 12] * 980 - p; q2 = dict(q, p=p / 980, av=voi * np.maximum(d, 0) ** 1.5 / 8000 ** 1.5, af=np.maximum(p, 0) ** 1.5 * np.sqrt(np.where(Ac > 2e-4, Ac, 0)) / 8000 ** 1.5, ah=np.maximum(d, 0) ** 1.5 * np.sqrt(np.maximum(x[:, 10], .01)) / 8000 ** 1.5, m=np.array(m), shape=(np.array(A), np.array(Ls)), z=z, jw=j); return q2, render_folds(q2, PF)
VER_ = {'commands fitted to the film': 'a command for every segment (from the film)', 'inside the regions, nearest to the film': 'nearest to the film inside the regions', 'regions': 'regions, planned ahead, smallest movement of the surface', 'constant commands': 'constant commands'}
if __name__ == '__main__' and ARG == ['report']: json.dump({k: v for i in (0, 1) for k, v in json.load(open(f'{DATA}/tongue_sound/{i}.json')).items()}, open('results/tongue_sound.json', 'w'), indent=1)
elif __name__ == '__main__':
    out = {}; d_ = pathlib.Path(f'{DATA}/tongue_sound'); d_.mkdir(exist_ok=True)
    for si, q in enumerate(sentences()):
        if ARG and int(ARG[0]) != si: continue
        K = pickle.load(open(f'{DATA}/regions_sentence{si}_1.0_0.05.pkl', 'rb')); s0 = render_folds(q, PF); r = ref(q['t0'], len(s0)); D = {'earlier synthesis (rigid tongue, paths fitted to film and formants)': round(float(dist(s0, r)[0]), 2)}
        for nm, k in VER_.items(): q2, s = sound(q, dict(K['keep'][k], case=K['case']), LAGS[si]); D[nm] = round(float(dist(s, r)[0]), 2); wv = q['wF'] > 0; F = np.array(jax.vmap(formants_from_area)(*map(f4, q2['shape']))); D[nm + ', F1 to F3 %'] = (100 * np.median(abs(F / q['Ft'] - 1)[wv], 0)).round(1).tolist(); sf.write(d_ / f'{si}_{nm[:12]}.wav', s / abs(s).max() * .9, FS); pickle.dump(dict(q=q2, s=s), open(d_ / f'{si}_{nm[:12]}.pkl', 'wb'))
        out[f'sentence {si + 1}, mean distance of the spectra, dB'] = D; print(si + 1, D, flush=True)
    json.dump(out, open(f'{DATA}/tongue_sound/{ARG[0]}.json', 'w')) if ARG else None
