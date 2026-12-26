"""Where does the closure rule (level at 0.9 to 4 kHz halfway down, in dB) fall against the instant the lips meet?
Steady voicing, lips closing at the speeds seen in the film (6 to 16 cm/s), with the recording's noise 10 to 35 dB under the vowel.
Writes results/closure_rule.json: rule minus contact, in ms, for the halfway point and for the points where 25% and 10% of the fall is left."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np, jax.numpy as jnp
from vt.geometry import *; from vt.synth import tract_filters, lf_table; from vt.acoustics import RHO
an = KNS; f = np.arange(900., 4000., 110.); w = 2 * np.pi * f; ag = .04; zg = 2 * 8000. / (ag * np.sqrt(2 * 8000. / 1.1 / RHO)) + 1j * w * RHO * .3 / ag; src = np.abs(np.fft.rfft(np.tile(lf_table(1.)[0], 1), 400))[np.clip(np.round(f / 110).astype(int), 1, 200)]
VOW = {'ə': {}, 'ɛ': dict(TBx=.6, TBy=.2), 'ɑ': dict(TBx=-.7, TBy=-.7, JA=1.2)}
def level(gap, x, width):
    A, L = (np.array(v) for v in area_function(jnp.array(x), an)); A[-2:] = np.maximum(.75 * width * gap, 1e-5); import vt.synth as S; S.AMIN = 1e-5
    return 10 * np.log10((np.abs(tract_filters(f, A, L, 0., zg)[0] * src) ** 2).sum())
out = []
for v, q in VOW.items():
    x = NEUTRAL.copy(); [x.__setitem__(IDX[k], a) for k, a in q.items()]
    for width in (1.5, 3.):
        g = np.r_[0, np.geomspace(1e-4, 1.2, 60)]; Lg = np.array([level(a, x, width) for a in g]); top = level(.5, x, width)
        for speed in (6., 10., 16.):
            t = np.arange(-120, 60, .25); gap = np.clip(-t / 1000 * speed, 0, .8); P = 10 ** (np.interp(gap, g, Lg) / 10)
            for floor in (10, 20, 35):
                p = np.convolve(P + 10 ** ((top - floor) / 10), np.ones(12) / 12, 'same')[12:-12]; z = 10 * np.log10(p); tt = t[12:-12]; pre = z[(tt > -60) & (tt < -40)].mean(); lo = z[tt > 20].mean()
                out.append(dict(vowel=v, width=width, speed=speed, floor=floor, **{str(int(100 * c)): float(tt[np.where(z > lo + c * (pre - lo))[0][-1]]) for c in (.5, .25, .1)}))
json.dump(out, open('results/closure_rule.json', 'w'), ensure_ascii=False, indent=0)
for fl in (10, 20, 35): print(fl, 'dB:', {c: [round(float(np.percentile([o[c] for o in out if o['floor'] == fl], p)), 1) for p in (0, 50, 100)] for c in ('50', '25', '10')})
