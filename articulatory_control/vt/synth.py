"""Sound from the simulated sources.

Voice: Liljencrants-Fant flow derivative per glottal cycle (shape parameter Rd), amplitude from transglottal pressure, with
small cycle-to-cycle variation. Aspiration: noise at the glottis, gated by the open phase during voicing. Frication: noise as a
pressure source just in front of the tightest constriction. All sources pass through the lossy tract, terminated by the
glottal impedance (which widens F1 when the glottis is open), updated every 2.5 ms."""
import numpy as np, jax, jax.numpy as jnp
from scipy import signal
from .motor import fluctuation; from .geometry import *; from .acoustics import transfer, RHO, C, _chain, _zrad, AMIN, NAS_A, NAS_L
FS = 16000
def lf_table(Rd, N=400):
    """One period of the LF flow derivative (unit negative peak), after Fant (1995)."""
    Ra = (-1 + 4.8 * Rd) / 100; Rk = (22.4 + 11.8 * Rd) / 100; Rg = Rk / 4 * (.5 + 1.2 * Rk) / (.11 * Rd - Ra * (.5 + 1.2 * Rk)); Tp = 1 / (2 * Rg); Te = Tp * (1 + Rk); Ta = max(Ra, 1e-3); wg = np.pi / Tp
    eps = 1 / Ta
    for _ in range(60): eps = (1 - np.exp(-eps * (1 - Te))) / Ta
    t = (np.arange(N) + .5) / N; ret = lambda q: -(np.exp(-eps * (q - Te)) - np.exp(-eps * (1 - Te))) / (eps * Ta)
    A2 = np.trapezoid(ret(np.linspace(Te, 1, 400)), np.linspace(Te, 1, 400)); lo, hi = -20., 60.
    for _ in range(60):
        al = .5 * (lo + hi); q = np.linspace(0, Te, 600); E0 = -1 / (np.exp(al * Te) * np.sin(wg * Te)); s = np.trapezoid(E0 * np.exp(al * q) * np.sin(wg * q), q) + A2; (lo, hi) = (al, hi) if s > 0 else (lo, al)
    E0 = -1 / (np.exp(al * Te) * np.sin(wg * Te)); return np.where(t < Te, E0 * np.exp(al * t) * np.sin(wg * t), ret(t)), Te
def voice(f0, amp, rd, sr, jitter=.003, shimmer=.007, drift=.003, seed=0):
    """LF pulse train at sr; f0, amp, rd are sample-rate tracks. Slow drift stands for firing motor units in the cricothyroid, jitter and
    shimmer for airflow noise; their sizes are those of the vocal fold model (experiments/voice_variation.py)."""
    rng = np.random.default_rng(seed); n = len(f0); q = fluctuation(np.full(int(n / sr * 1000) + 2, .25), rng=rng) - 1; f0 = f0 * (1 + drift * np.interp(np.arange(n) / sr, np.arange(len(q)) / 1000, q / q.std())); out = np.zeros(n); op = np.zeros(n); i = 0.; grid = np.linspace(.4, 2.7, 24); tab = [lf_table(r) for r in grid]
    while i < n - 2:
        k = int(i); T = sr / f0[k] * (1 + jitter * rng.normal()); a = amp[k] * (1 + shimmer * rng.normal()); g = tab[int(np.argmin(abs(grid - rd[k])))]; j = np.arange(int(np.ceil(i)), min(int(i + T) + 1, n)); ph = (j - i) / T; ok = ph < 1
        out[j[ok]] = a * np.interp(ph[ok], (np.arange(400) + .5) / 400, g[0]); op[j[ok]] = ph[ok] < g[1]; i += T
    return out, op
def tract_filters(f, A, L, vel, zg, j=None):
    """(glottis -> lips with a glottal shunt zg, constriction -> lips)."""
    w = 2 * np.pi * np.maximum(f, 20.); A = np.maximum(A, AMIN); n_vel = 23; Zr = _zrad(w, A[-1])
    if vel > .02: An = NAS_A.copy(); An[0] = vel; Mn = _chain(w, An, NAS_L); Zrn = _zrad(w, An[-1]); dn = Mn[2] * Zrn + Mn[3]; Zn = (Mn[0] * Zrn + Mn[1]) / dn; tn = 1 / dn
    M1 = _chain(w, A[n_vel:], L[n_vel:]); d = M1[2] * Zr + M1[3]; Zf = (M1[0] * Zr + M1[1]) / d; t1 = 1 / d
    if vel > .02: Zp = Zf * Zn / (Zf + Zn); t1 = Zn / (Zf + Zn) * t1 + Zf / (Zf + Zn) * tn
    else: Zp = Zf
    M0 = _chain(w, A[:n_vel], L[:n_vel]); d0 = M0[2] * Zp + M0[3]; Zin = (M0[0] * Zp + M0[1]) / d0; H = t1 / d0 * zg / (zg + Zin); Hc = None
    if j is not None:
        Mf = _chain(w, A[j:], L[j:]); df = Mf[2] * Zr + Mf[3]; Z2 = (Mf[0] * Zr + Mf[1]) / df; Mb = _chain(w, A[:j][::-1], L[:j][::-1]); Zb = (Mb[0] * zg + Mb[1]) / (Mb[2] * zg + Mb[3]); Hc = 1 / df / (Z2 + Zb)
    return H, Hc
P0 = dict(voice=1.0, fa=1e5, lead=0, asp=1.0, fric=3.0, rd=.5, rd_soft=.6, asp_v=.1, bw=1.0, fr_tilt=0.)      # LF source
PF = {**P0, 'fa': 600., 'lead': 5, 'asp': .5, 'asp_v': .05, 'fric': 5.}                                   # vocal fold model
def fold_voice(ct, ps, ga, po, n, dt=.005, ta=.2, lc=.6, an=None, r=3, seed=0, fa=2000., lead=2):
    """Source from the vocal fold model: control tracks per frame -> flow derivative and open flag at FS, and mean flow per frame.
    fa: corner of the closing phase (the folds do not close along their whole length at once). lead: frames by which adduction runs
    ahead of the threshold-based voicing, because oscillation takes a few cycles to build up. Glottal turbulence shakes the folds, and the muscles act
    through firing motor units (vt/motor.py)."""
    from .folds import posture, run, Larynx
    an = an or Larynx(); k = np.arange(n * r) / FS / r; up = lambda v: np.interp(k, np.arange(len(v)) * dt, v); rng = np.random.default_rng(seed); ms = np.arange(0, k[-1] + .002, .001)
    act = lambda a, m: (lambda v: np.interp(k, ms, v * fluctuation(v, muscle=m, rng=rng)))(np.interp(ms, np.arange(len(ct)) * dt, np.broadcast_to(np.asarray(a, float), (len(ct),))))
    ga = np.minimum(ga, np.r_[ga[lead:], np.full(lead, ga[-1])]) if lead else ga; P, _ = posture(act(ct, 'CT'), act(ta, 'TA'), act(lc, 'LCA'), an); ug, ag, _, _ = run(P, up(ps) * 980., up(po) * 980. + 150. * rng.normal(size=len(k)), FS * r, up(np.maximum(ga - .045, 0)) / 2 / an.L0, np.array([.01, .01, 0., 0., 0., 0., 0., 0.]))
    q = np.exp(-2 * np.pi * fa / FS / r); d = signal.resample_poly(signal.lfilter([1 - q], [1, -q], np.gradient(ug)) * FS * r, 1, r)[:n] / 8e5; mean = np.convolve(ug, np.ones(int(.015 * FS * r)) / int(.015 * FS * r), 'same')[::int(dt * FS * r)][:len(ct)]; return d, (ag[::r][:n] > .01).astype(float), mean
def synth(X, av, af, ah, m, f0, par=P0, an=KNS, dt=.005, seed=0, gain=None, src=None, shape=None):
    T = len(X); hop = int(FS * dt / 2); n = 2 * T * hop; tt = np.arange(n) / FS; tk = np.arange(T) * dt; up = lambda v: np.interp(tt, tk, v); rng = np.random.default_rng(seed); g = np.ones(T) if gain is None else gain
    # voice at 4x the rate, then decimated, so that pulse edges do not alias
    r = 4; tf = np.arange(n * r) / FS / r; uf = lambda v: np.interp(tf, tk, v); amp = np.sqrt(np.maximum(av * g, 0)) ** 2; soft = np.clip(1 - av * g / .8, 0, 1); vs, op = voice(uf(f0), uf(amp), uf(np.clip(par['rd'] + par['rd_soft'] * soft + 6. * np.clip(X[:, 10] - .05, 0, .2), .5, 2.7)), FS * r, seed=seed); vs = signal.resample_poly(vs, 1, r); op = op[::r]
    
    if src is not None: vs, op = src
    vs = vs[:n] * par['voice']; ns = rng.normal(size=(2, n)); vo = up((av > .02).astype(float)); wide = up(np.clip((X[:, 10] - .055) / .1, 0, 1))
    asp = signal.lfilter([1], [1, -.5], ns[0]) * up(ah * g) * (par['asp'] * wide * (1 - .5 * vo) + par['asp_v'] * vo) * (1 - .6 * vo * (1 - op[:n]))
    fr_ = signal.lfilter([1, par['fr_tilt']], [1], ns[1]) * up(np.minimum(af, 1.2) * g) * par['fric']
    AL = jax.jit(jax.vmap(lambda x: area_function(x, an)))(jnp.array(np.repeat(X, 2, 0)[1:-1] * .5 + np.repeat(X, 2, 0)[:-2] * .5)); A, Ls = np.array(AL[0]), np.array(AL[1])
    if shape is not None: half = lambda v: np.repeat(v, 2, 0)[1:-1] * .5 + np.repeat(v, 2, 0)[:-2] * .5; A, Ls = half(np.asarray(shape[0])), half(np.asarray(shape[1]))          # areas and lengths per control step from another tract, such as the deformable tongue
    N = 1024; f = np.fft.rfftfreq(N, 1 / FS); out = np.zeros(n + N); L = 2 * hop; win = signal.windows.hann(L, sym=False); w = 2 * np.pi * np.maximum(f, 20.); rad = 1j * w * RHO / 4 / np.pi / 30.; tap = np.where(f > 6500, np.clip((7900 - f) / 1400, 0, 1), 1.); ends = [3 + N_PH + N_POL + 3, 3 + N_PH + N_POL + 10, 3 + NSEC - 2]
    for t in range(2 * T - 3):
        a = t * hop; k = min(t // 2, T - 1)
        if av[k] + ah[k] + af[k] < 1e-4: continue
        ag = max(X[k, 10], .02); p = 8000.; ug = ag * np.sqrt(2 * p / 1.1 / RHO); zg = par['bw'] * 2 * p / ug + 1j * w * RHO * .3 / ag; j = min(ends[int(np.argmin(m[k]))] + 1, 3 + NSEC - 1) if af[k] > 2e-3 else None
        H, Hc = tract_filters(f, A[t], Ls[t], float(X[k, 8]), zg, j)
        # the LF pulse is already the flow derivative: only the 1/(4 pi r) factor remains
        y = np.fft.rfft(vs[a:a + L] * win, N) * H * 25. + np.fft.rfft(asp[a:a + L] * win, N) * H * rad * 25
        if Hc is not None: y = y + np.fft.rfft(fr_[a:a + L] * win, N) * Hc * rad * 2.5e3
        out[a:a + N] += np.fft.irfft(y * tap, N)
    return out[:n]
