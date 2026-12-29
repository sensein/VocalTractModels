"""One talker's feedback control and learning, reduced to a single sound measure (F1, F2, or F0 in relative units).

Within a trial (5 ms steps) a feedback command is driven by the delayed auditory error and the delayed somatosensory error, and moves
the articulators through a critically damped system. Across trials a share of that command is added to the feedforward command, as
in DIVA. Everything is linear, so a trial is fully described by its response to a unit shift and to a unit feedforward error. The
full tract model (control/sim.py) behaves the same way near a vowel; people/check.py compares them.

gA, gS: auditory and somatosensory feedback gains (1/s). tauA: auditory delay (s). lam: learning rate per trial. leak: decay (1/s).
omega: articulator speed (rad/s), a property of the body rather than of control. drift, noise,
wobble: trial-to-trial production noise, measurement offset per trial, and variation within a trial; sizes follow the residual spread of
the published data in people/public_data.py (0.06 of F1)."""
import numpy as np, numba as nb
from typing import NamedTuple
DT = .005
class Talker(NamedTuple):
    gA: float = 2.5; gS: float = 4.0; tauA: float = .12; lam: float = .1; leak: float = 4.0; tauS: float = .04; omega: float = 30.; drift: float = .035; noise: float = .04; wobble: float = .015
@nb.njit(cache=True)
def _kernel(gA, gS, tA, tS, leak, w, n, P, x0):
    """Response of the produced sound to a shift P(t) of what is heard and a constant feedforward error x0."""
    dA, dS = int(round(tA / DT)), int(round(tS / DT)); y = np.zeros(n); fb = np.zeros(n); f = 0.; a = 0.; v = 0.; ex = np.exp(-w * DT)
    for t in range(n):
        eA = -(y[t - dA] + P[t - dA]) if t >= dA else 0.; eS = -y[t - dS] if t >= dS else 0.
        f += DT * (gA * eA + gS * eS - leak * f); e = a - f; k = v + w * e; a = f + (e + k * DT) * ex; v = (v - w * k * DT) * ex; y[t] = x0 + a; fb[t] = f
    return y, fb
def kernels(q, n=80, onset=0.):
    """Curves over a vowel of n steps for a unit shift that starts `onset` s after voicing, and for a unit feedforward error."""
    P = (np.arange(n) * DT >= onset).astype(float); z = np.zeros(n); yP, fP = _kernel(q.gA, q.gS, q.tauA, q.tauS, q.leak, q.omega, n, P, 0.); yX, fX = _kernel(q.gA, q.gS, q.tauA, q.tauS, q.leak, q.omega, n, z, 1.); L = int(round((q.tauA + .045) / DT)); return yP, yX, fP[min(L, n - 1):].mean(), fX[min(L, n - 1):].mean()
def run(q, shifts, masked=None, n=80, onset=0., rng=None):
    """A session: one shift per trial (relative units) -> produced curves (trials x time) and the feedforward state.
    masked trials give no auditory error. Without rng there is no noise."""
    yP, yX, fP, fX = kernels(q, n, onset); m = kernels(q._replace(gA=0.), n, onset); ff = 0.; Y = np.zeros((len(shifts), n)); S = np.zeros(len(shifts))
    for i, p in enumerate(shifts):
        d = q.drift * rng.normal() if rng is not None else 0.; mk = masked is not None and masked[i]; x = ff + d; k = m if mk else (yP, yX, fP, fX); p = 0. if mk else p; Y[i] = p * k[0] + x * k[1]; S[i] = ff; ff = ff + q.lam * (p * k[2] + x * k[3])
        if rng is not None: Y[i] += q.noise * rng.normal() + q.wobble * np.interp(np.arange(n), np.arange(0, n + 10, 10), rng.normal(size=n // 10 + 1))
    return Y, S
FIT = ('gA', 'gS', 'tauA', 'lam'); LOW = np.array([0., 0., .06, 0.]); HIGH = np.array([15., 15., .25, 1.])
def bins(Y, w=8): return Y[:, :Y.shape[1] // w * w].reshape(len(Y), -1, w).mean(2)
def fit(sessions, base=Talker(), prior=None, starts=4, seed=0, free_body=False):
    """sessions: list of dict(shifts, masked, onset, Y). Least squares on 40-ms bins; trial offsets are allowed for in the weights."""
    from scipy.optimize import least_squares
    names = FIT + ('omega',) if free_body else FIT; lo, hi = (np.r_[LOW, 10.], np.r_[HIGH, 80.]) if free_body else (LOW, HIGH); s0 = np.array([6., 8., .18, .3, 45.])[:len(names)]
    B = [bins(s['Y']) for s in sessions]; rng = np.random.default_rng(seed)
    def res(v):
        q = base._replace(**dict(zip(names, v))); R = []
        for s, b in zip(sessions, B):
            Y, _ = run(q, s['shifts'], s.get('masked'), s['Y'].shape[1], s.get('onset', 0.)); e = b - bins(Y); m = e.mean(1, keepdims=True); R += [((e - m) / .012).ravel(), (m / .055).ravel()]      # shape within a trial is measured better than its level
        if prior is not None: R.append((v[:4] - prior[0]) / prior[1])
        return np.concatenate(R)
    best = min((least_squares(res, np.clip(lo + rng.random(len(lo)) * (s0 - lo), lo + 1e-3, hi - 1e-3), bounds=(lo, hi), x_scale=[1, 1, .02, .05, 10][:len(lo)], diff_step=.02) for _ in range(starts)), key=lambda r: r.cost); return dict(zip(names, best.x)), best.cost
def pulse_session(n=160, size=.25, share=.33, seed=0, probe=True):
    """Unexpected shifts up and down on a third of the trials, the rest unshifted."""
    r = np.random.default_rng(seed); s = np.zeros(n); k = np.sort(r.choice(np.arange(2, n - 1, 2), int(n * share), False)); s[k] = size * np.where(np.arange(len(k)) % 2 == 0, 1, -1)[r.permutation(len(k))]; return s
def ramp_session(base=20, ramp=30, hold=60, after=40, size=.25): return np.r_[np.zeros(base), np.linspace(0, size, ramp), np.full(hold, size), np.zeros(after)]
