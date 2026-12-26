"""The four controllers with muscle commands.

A command has 19 numbers: 17 activations (ten for the jaw and tongue, seven for the lips; vt/face.py), then positions of the velum and larynx.
A posture has 11: the ten articulators and the spreading of the lip corners. The controller knows the muscles through a static internal model (how much
a small change of activation moves the resting posture), as well as a learned model from posture to formants and constrictions, as the position version
does. Feedback commands are activations, and DIVA stores them. State-based laws predict the movement with the muscle model and ask for the
force that would move the estimated state."""
from control.sim import *; from vt import face as M; from vt.plant import finish; from control.forward import SPREAD
NM, NC, NY = M.NM, 19, 11; FM11 = jax.tree.map(jnp.array, pickle.load(open(pathlib.Path(__file__).parents[1] / 'results/forward_spread.pkl', 'rb')))
IQ, IP = jnp.array([0, 1, 2, 3, 4, 5, 6, 7, 10]), jnp.array([8, 9]); SY = jnp.r_[SC, SPREAD[2]]; WY = SY ** 2; WC = jnp.concatenate([jnp.full(NM, .12 ** 2), W2[IP]]); LAG_M = 16
LOy, HIy = jnp.r_[LOo.at[7].set(-.2), SPREAD[0]], jnp.r_[HIo, SPREAD[1]]; LOc, HIc = jnp.r_[jnp.zeros(NM), LOo[IP]], jnp.r_[jnp.ones(NM), HIo[IP]]; WQ = jnp.array([22., 25., 25., 32., 32., 34., 34., 28., 28.])
def zy(y): return net(FM11, y)
def wide(spec):
    """Adds the lip corners, which the film does not show, as an unspecified posture. Pressed lips push back here, so a lip closure asks for contact (0.8 mm of compression), not for the depth used with position commands."""
    if spec.xref.shape[1] > NO: return spec
    return spec._replace(xref=jnp.c_[spec.xref, jnp.zeros(len(spec.xref))], tolx=jnp.r_[jnp.broadcast_to(spec.tolx, (NO,)) if jnp.ndim(spec.tolx) < 2 else spec.tolx[0], 9.], c=spec.c.at[:, 0].set(jnp.maximum(spec.c[:, 0], -.08)))
def gain(q, a):
    """Change of the resting posture per unit of activation (9, 17)."""
    K = -jax.jacfwd(M.static)(q, a); K = .5 * (K + K.T); w, V = jnp.linalg.eigh(K); return (V / jnp.maximum(w, .3)) @ V.T @ M.pull(q)
def motor(y, a): """Posture change per unit of command (11, 19)."""; return jnp.zeros((NY, NC)).at[IQ, :NM].set(gain(y[IQ], a)).at[IP, NM + jnp.arange(2)].set(1.)
def hold(f, R, co=.0, n=25):
    """Activations, starting from the common level co, that pull with force f (N): alternate projection on the force and on 0 to 1."""
    H = R.T @ jnp.linalg.inv(R @ R.T + 1e-4 * jnp.eye(M.NQ)); return jax.lax.fori_loop(0, n, lambda i, a: jnp.clip(a + H @ (f - R @ a), 0., 1.), jnp.full(NM, co))
def share(B, e, lam, a):
    """Command change for a posture or sound error. Muscles already at rest cannot relax further, so their share goes to the others in a second pass."""
    d = pinv(B, WC, lam) @ e; W = jnp.where((a < .01) & (d < 0), 1e-3, 1.) * WC; d = pinv(B, W, lam) @ e; W = jnp.where((a < .01) & (d < 0), 1e-3, 1.) * W; return pinv(B, W, lam) @ e
def posture_cmd(y, co=.02): q = y[IQ]; return jnp.concatenate([hold(-M.static(q, jnp.zeros(NM)), M.pull(q), co), y[IP]])
def move(y, v, am, u, load, dt=DT):
    """One step of the 11 posture coordinates; load in N on the nine moved by muscles."""
    q, vq, am = M.step((y[IQ], v[IQ], am), u[:NM], load, lh=y[9]); w = jnp.array(OMEGA)[IP]; p, vp = art_step(y[IP], v[IP], u[NM:], omega=w); return y.at[IQ].set(q).at[IP].set(p), v.at[IQ].set(vq).at[IP].set(vp), am
@partial(jax.jit, static_argnames=('model',))
def run_m(model, spec, uff, x0, load, fshift, key, g=G0, noise=0., mask=0., co=.02, an=KNS):
    T = spec.F.shape[0]; y0 = jnp.r_[x0[:NO], 0.] if len(x0) == 13 else x0[jnp.r_[jnp.arange(NO), 13]]; x0 = x0[:13]; s0 = init_state(x0, an); z0 = zy(y0); a0 = uff[0, :NM]; tile = lambda v, n: jnp.tile(v, (n + 1, 1)); wl = jnp.array(OMEGA)[NO:]
    car = dict(st=s0, y=y0, vy=jnp.zeros(NY), am=a0, fb=jnp.zeros(NC), fa=jnp.zeros(NC), xh=y0, vh=jnp.zeros(NY), ah=a0, buf=dict(z=tile(z0, DA), xs=tile(y0, DS), xh=tile(y0, DA), v=jnp.zeros(DA + 1)))
    def step(c, i):
        t, k = i; st, buf, fb, fa, xh = c['st'], c['buf'], c['fb'], c['fa'], c['xh']; zA, vA = buf['z'][0], buf['v'][0] * (1 - mask); xS = buf['xs'][0]; ta, ts = jnp.maximum(t - DA, 0), jnp.maximum(t - DS, 0); lar = spec.lar[t]; vh, ah = c['vh'], c['ah']
        if model in ('ART', 'DIVA'):
            an_ = jnp.r_[jnp.clip(uff[ts, :NM] + fb[:NM] + fa[:NM], 0, 1), 1., 1.]; B = motor(xS, an_[:NM]); inv = lambda e, lam=1e-3: share(B, e, lam, an_)
        if model == 'ART': fb = fb * (1 - g.leak) + g.som * inv((spec.xref[ts] - xS) * (spec.tolx < 5)); u = uff[t] + fb
        elif model == 'DIVA':
            J = jax.jacfwd(zy)(xS) @ B; dA = share(J[:3], dead(spec.F[ta] - zA[:3], spec.tolF) * vA * spec.wF[ta], .01, an_); cS = zy(xS)[3:]; wc = spec.wc[ts]
            eC = wc * jnp.minimum(spec.c[ts] - cS, 0.) + wc * jnp.maximum(spec.c[ts] - .18 - cS, 0.) + (1 - wc) * jnp.maximum(.2 - cS, 0.); dC = share(J[3:], jnp.clip(eC, -.5, .5), .02, an_)
            fa = fa * (1 - g.leak) + g.aud * dA; fb = fb * (1 - g.leak) + g.tac * dC + g.som * inv(dead(spec.xref[ts] - xS, spec.tolx)); u = g.ff * uff[t] + (1 - g.ff) * uff[0] + fb + fa
        else:
            corr = g.kest_s * (xS - buf['xh'][DA - DS])
            if model == 'SFC': xp = buf['xh'][0]; J = jax.jacfwd(lambda q: zy(q)[:3])(xp); corr = corr + g.kest_a * pinv(J, WY, .01) @ ((zA[:3] - zy(xp)[:3]) * vA)
            xh = xh + corr; buf = dict(buf, xh=buf['xh'] + corr); J = jax.jacfwd(zy)(xh)[3:] * spec.wc[t][:, None]; P = pinv(J, WY, .003); go = xh + g.task * P @ (spec.wc[t] * (spec.c[t] - zy(xh)[3:])) + (jnp.eye(NY) - P @ J) @ (3. * g.neutral * (spec.xref[t] - xh)); go = jnp.clip(go, LOy, HIy)
            q, vq = xh[IQ], vh[IQ]; acc = WQ ** 2 * (go[IQ] - q) - 2 * WQ * vq; f = M.MASS * acc / 1e5 + M.BP * vq - M.static(q, jnp.zeros(NM)); want = hold(f, M.pull(q, vq), co, 12); u = jnp.concatenate([ah + 2.5 * (want - ah), go[IP]])
        u = jnp.clip(u, LOc, HIc)
        if model in ('TD', 'SFC'): xh, vh, ah = move(xh, vh, ah, u, jnp.zeros(M.NQ))
        n = noise * jax.random.normal(k, (NC,)) * jnp.concatenate([u[:NM], SC[IP]]); y, vy, am = move(c['y'], c['vy'], c['am'], u + n, load[t]); xl, vl = art_step(st['x'][NO:], st['v'][NO:], lar[1:], omega=wl)
        vel, vv = art_step(st['x'][8], st['v'][8], lar[0], omega=jnp.array(OMEGA)[8]); y = y.at[8].set(vel); st, o = finish(st, jnp.r_[y[:NO], xl], jnp.r_[vy[:NO].at[8].set(vv), vl], an._replace(lip_sp=y[10]))
        zn = jnp.concatenate([jnp.log(o['F'] * jnp.array([1 + fshift[t], 1., 1.])), o['c']]); roll = lambda b, v: jnp.concatenate([b[1:], v[None]]); buf = dict(z=roll(buf['z'], zn), v=roll(buf['v'], o['voi']), xs=roll(buf['xs'], y), xh=roll(buf['xh'], xh))
        out = {q: o[q] for q in ('x', 'F', 'c', 'Ac', 'm', 'p', 'ug', 'uc', 'un', 'voi', 'av', 'af', 'ah')}; out.update(y=y, u=u, fb=fb, fa=fa, xh=xh, act=am); return dict(st=st, y=y, vy=vy, am=am, fb=fb, fa=fa, xh=xh, vh=vh, ah=ah, buf=buf), out
    return jax.lax.scan(step, car, (jnp.arange(T), jax.random.split(key, T)))[1]
def learn_m(spec, uff, x0, n=60, lam=.8, decay=12., film=False, g=G0, key=jax.random.PRNGKey(0), lag=LAG_M):
    """DIVA learning with activations: as learn_ff in control/sim.py."""
    T = uff.shape[0]; h = []; spec = wide(spec); z = jnp.zeros((T, M.NQ)); f0 = jnp.zeros(T); k = jnp.hanning(9); k = k / k.sum(); ready = film
    for i in range(n):
        o = run_m('DIVA', spec, uff, x0, z, f0, key, g if ready else g._replace(som=0.)); q = score(spec, o); good = (not np.isfinite(q['Ac']) or q['Ac'] < .003 or np.array(spec.c).max() > .01) and q['F'][:2].max() < 5
        if good and not ready: ready = True; spec = spec._replace(xref=o['y'], tolx=.25 * SY)
        elif ready and not film: spec = spec._replace(xref=.8 * spec.xref + .2 * o['y'])
        sh = lambda v, L: jnp.concatenate([v[L:], jnp.tile(v[-1:], (L, 1))]); dfb = jnp.concatenate([sh(o['fb'], DS + lag)[:, :NM] + sh(o['fa'], DA + lag)[:, :NM], sh(o['fb'], DS + LAG)[:, NM:] + sh(o['fa'], DA + LAG)[:, NM:]], 1)
        dfb = jax.vmap(lambda v: jnp.convolve(jnp.pad(v, 4, mode='edge'), k, 'valid'), 1, 1)(dfb); uff = jnp.clip(uff + lam / (1 + i / decay) * dfb, LOc, HIc); h.append(dict(q, ready=ready, x=np.array(o['x'][:, :NO])))
    return uff, spec, h
