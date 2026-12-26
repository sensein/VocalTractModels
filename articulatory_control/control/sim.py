"""Closed-loop simulation of four controllers on the same plant.

u(t) commands articulator positions. The plant (vt/plant.py) adds articulator
dynamics, airflow, voicing, and sound. Sensory signals reach the controller after
TAU_A and TAU_S. The controller sees the plant only through these signals, the
learned forward model (control/forward.py), and its own past commands.
"""
import sys, pathlib, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import jax, jax.numpy as jnp, numpy as np
from functools import partial
from typing import NamedTuple
from vt.plant import *
from control.forward import net, SC, MID
FM = jax.tree.map(jnp.array, pickle.load(open(pathlib.Path(__file__).parents[1] / 'results/forward.pkl', 'rb')))
TAU_A, TAU_S = 0.100, 0.040
DA, DS = int(TAU_A / DT), int(TAU_S / DT); W2 = SC ** 2; NO = N_ORAL
LOo, HIo = jnp.array(LO[:NO]), jnp.array(HI[:NO])
class Gains(NamedTuple):
    aud: float = 0.012      # auditory feedback (per 5-ms step)
    som: float = 0.020       # somatosensory feedback (posture)
    tac: float = 0.05       # constriction (tactile) feedback
    leak: float = 0.02
    ff: float = 1.0
    task: float = 9.0       # task gain of the state-based laws
    kest_a: float = 0.06    # state correction from audition
    kest_s: float = 0.30    # state correction from somatosensation
    neutral: float = 0.10
G0 = Gains()
def zout(xo): return net(FM, xo)
def pinv(J, w, lam): return (w[:, None] * J.T) @ jnp.linalg.inv((J * w) @ J.T + lam * jnp.eye(J.shape[0]))
class Spec(NamedTuple):
    """Goals per time step."""
    F: jnp.ndarray      # log formant targets (T, 3)
    wF: jnp.ndarray     # weight of the auditory goal (T,)
    tolF: jnp.ndarray   # half width of the auditory region (3,)
    c: jnp.ndarray      # constriction targets (T, 4)
    wc: jnp.ndarray     # which constrictions are specified (T, 4)
    lar: jnp.ndarray    # velum, glottis, tension, pressure commands (T, 4)
    xref: jnp.ndarray   # reference posture for ART, or learned somatosensory target for DIVA (T, 10)
    tolx: jnp.ndarray = 0.25 * SC   # half width of the somatosensory region per articulator (large = unspecified)
def dead(e, t): return jnp.sign(e) * jnp.maximum(jnp.abs(e) - t, 0)

@partial(jax.jit, static_argnames=('model',))
def run(model, spec, uff, x0, load, fshift, key, g=G0, noise=0.0, mask=0.0, an=KNS, ps_add=0.0):
    T = spec.F.shape[0]; w = jnp.array(OMEGA)[:NO]
    s0 = init_state(x0, an); z0 = zout(x0[:NO])
    buf = dict(z=jnp.tile(z0, (DA + 1, 1)), xs=jnp.tile(x0[:NO], (DS + 1, 1)), xh=jnp.tile(x0[:NO], (DA + 1, 1)), v=jnp.zeros(DA + 1))
    car = dict(st=s0, fb=jnp.zeros(NO), fa=jnp.zeros(NO), xh=x0[:NO], vh=jnp.zeros(NO), buf=buf)
    def step(c, i):
        t, k = i; st, buf = c['st'], c['buf']
        # delayed sensation
        zA, vA = buf['z'][0], buf['v'][0] * (1 - mask); xS = buf['xs'][0]; ta, ts = jnp.maximum(t - DA, 0), jnp.maximum(t - DS, 0)
        xh = c['xh']; fb = c['fb']; fa = c['fa']
        if model in ('TD', 'SFC'):          # state estimate from efference copy, corrected by delayed prediction errors
            xpS = buf['xh'][DA - DS]; e_s = xS - xpS; corr = g.kest_s * e_s
            if model == 'SFC':
                xpA = buf['xh'][0]; J = jax.jacfwd(lambda q: zout(q)[:3])(xpA); eA = (zA[:3] - zout(xpA)[:3]) * vA
                corr = corr + g.kest_a * pinv(J, W2, .01) @ eA
            xh = xh + corr; buf = dict(buf, xh=buf['xh'] + corr)      # past estimates are corrected too, so no error is counted twice
        # command
        if model == 'ART':
            fb = fb * (1 - g.leak) + g.som * (spec.xref[ts] - xS); u = uff[t] + fb
        elif model == 'DIVA':
            J = jax.jacfwd(zout)(xS); eF = dead(spec.F[ta] - zA[:3], spec.tolF) * vA * spec.wF[ta]
            dA = pinv(J[:3], W2, .01) @ eF
            cS = zout(xS)[3:]; eC = spec.wc[ts] * jnp.minimum(spec.c[ts] - cS, 0.0)      # the constriction must be at least this tight
            eC = eC + spec.wc[ts] * jnp.maximum(spec.c[ts] - 0.18 - cS, 0.0)       # nor should the tissue be compressed much further
            free = 1 - spec.wc[ts]; eC = eC + free * jnp.maximum(0.2 - cS, 0.0)        # and unintended contact is an error
            dC = pinv(J[3:], W2, .02) @ jnp.clip(eC, -.5, .5)
            dS = dead(spec.xref[ts] - xS, spec.tolx)
            fa = fa * (1 - g.leak) + g.aud * dA; fb = fb * (1 - g.leak) + g.tac * dC + g.som * dS; u = g.ff * uff[t] + (1 - g.ff) * x0[:NO] + fb + fa
        else:
            J = jax.jacfwd(zout)(xh)[3:]; z = zout(xh)[3:]; wc = spec.wc[t]
            P = pinv(J * wc[:, None], W2, .003); dz = wc * (spec.c[t] - z)
            N_ = jnp.eye(NO) - P @ (J * wc[:, None]); lookahead = c['vh'] * 0.0
            u = xh + lookahead + g.task * P @ dz + N_ @ (3.0 * g.neutral * (spec.xref[t] - xh)); fb = fb
        u = jnp.clip(u, LOo, HIo)
        if model in ('TD', 'SFC'):
            xh2, vh2 = art_step(xh, c['vh'], u, 0., DT, w)
        else: xh2, vh2 = xh, c['vh']
        n = noise * jax.random.normal(k, (NO,)) * SC
        U = jnp.concatenate([u + n, jnp.array([0., 0., 0.])]).at[8].set(spec.lar[t, 0]).at[10:13].set(spec.lar[t, 1:] + jnp.array([0., 0., ps_add]))
        st, o = plant_step(st, U, load[t], an)
        zn = jnp.concatenate([jnp.log(o['F'] * jnp.array([1 + fshift[t], 1., 1.])), o['c']])
        roll = lambda b, v: jnp.concatenate([b[1:], v[None]])
        buf = dict(z=roll(buf['z'], zn), v=roll(buf['v'], o['voi']), xs=roll(buf['xs'], o['x'][:NO]), xh=roll(buf['xh'], xh2))
        out = {q: o[q] for q in ('x', 'F', 'c', 'Ac', 'm', 'p', 'ug', 'uc', 'un', 'voi', 'av', 'af', 'ah')}; out['u'] = u; out['fb'] = fb; out['fa'] = fa; out['xh'] = xh2
        return dict(st=st, fb=fb, fa=fa, xh=xh2, vh=vh2, buf=buf), out
    return jax.lax.scan(step, car, (jnp.arange(T), jax.random.split(key, T)))[1]

LAG = 9     # articulator lag in steps
def learn_ff(spec, uff, x0, n=60, lam=0.8, decay=12., film=False, g=G0, key=jax.random.PRNGKey(0), fshift=None, load=None, an=KNS):
    """DIVA learning: the feedback command of each attempt is added to the feedforward command,
    earlier by the loop delay; the somatosensory target is tuned to the later attempts."""
    T = uff.shape[0]; h = []; z = jnp.zeros((T, 13)); f0 = jnp.zeros(T) if fshift is None else fshift; ld = z if load is None else load
    k = jnp.hanning(9); k = k / k.sum(); ready = film
    for i in range(n):
        o = run('DIVA', spec, uff, x0, ld, f0, key, g if ready else g._replace(som=0.0), an=an); q = score(spec, o)
        good = (not np.isfinite(q['Ac']) or q['Ac'] < .003 or np.array(spec.c).max() > .01) and q['F'][:2].max() < 5
        if good and not ready: ready = True; spec = spec._replace(xref=o['x'][:, :NO])      # somatosensory target from the first good attempt, then slowly updated
        elif ready and fshift is None and not film: spec = spec._replace(xref=.8 * spec.xref + .2 * o['x'][:, :NO])
        sh = lambda v, L: jnp.concatenate([v[L:], jnp.tile(v[-1:], (L, 1))])       # each pathway is credited earlier by its own loop delay
        dfb = sh(o['fb'], DS + LAG) + sh(o['fa'], DA + LAG)
        dfb = jax.vmap(lambda v: jnp.convolve(jnp.pad(v, 4, mode='edge'), k, 'valid'), 1, 1)(dfb)
        uff = jnp.clip(uff + lam / (1 + i / decay) * dfb, LOo, HIo); h.append(dict(q, ready=ready))
    return uff, spec, h
def score(spec, o):
    """Median formant error (%) where the vowel is voiced; closure reached; leak during closure."""
    v = (np.array(spec.wF) > .5) & (np.array(o['voi']) > .5); e = 100 * np.abs(np.expm1(np.log(np.array(o['F'])) - np.array(spec.F)))
    cl = np.array(spec.wc).max(1) > .5; m = np.array(o['Ac'])[cl].min() if cl.any() else np.nan
    return dict(F=np.median(e[v], 0) if v.any() else np.full(3, np.nan), Ac=float(m))
