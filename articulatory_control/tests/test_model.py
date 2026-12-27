import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np, jax, jax.numpy as jnp
from vt.acoustics import *; from vt.geometry import *
from vt.plant import aero_step, PH
def test_uniform_tube():
    L = 17.5; F = np.array(formants_from_area(jnp.full(60, 4.), jnp.full(60, L / 60))); e = L + .8 * np.sqrt(4 / np.pi)
    assert np.allclose(F, np.sqrt((C / 4 / e * np.array([1, 3, 5])) ** 2 + FW ** 2), rtol=.015)
def test_helmholtz():
    # compact 60 cm^3 cavity (short against the wavelength) with a 0.2 cm^2, 1 cm neck
    A = jnp.concatenate([jnp.full(20, 30.), jnp.full(4, .2)]); L = jnp.concatenate([jnp.full(20, .1), jnp.full(4, .25)])
    le = 1 + .8 * np.sqrt(.2 / np.pi); f = C / 2 / np.pi * np.sqrt(.2 / (60 * le)); assert abs(float(formants_from_area(A, L)[0]) / np.hypot(f, FW) - 1) < .03
def test_two_methods_agree():
    for an in (GEN, KNS):
        A, L = area_function(jnp.array(NEUTRAL), an); f = np.arange(50, 4500, 5.); a = np.array(formants_from_area(A, L)); b = peaks(f, transfer(f, A, L)); assert np.allclose(a, b, rtol=.04)
def test_flow_balance():
    # steady open tract: glottal flow equals oral flow; closed tract: pressure equalizes
    V = p = jnp.array(0.); v = jnp.array(1.)
    for _ in range(80): V, p, v, ug, uc, un = aero_step(V, p, v, .045, 8., .5, 0., 80., 0.)
    assert abs(float(ug - uc - un)) < .02 * float(ug) and 100 < float(ug) < 250
    V = p = jnp.array(0.)
    for _ in range(100): V, p, v, ug, uc, un = aero_step(V, p, v, .045, 8., 1e-5, 0., 80., 0.)
    assert abs(float(p) / 980 - 8) < .1 and float(v) == 0
def test_gradient():
    g = jax.jacfwd(lambda x: formants_from_area(*area_function(x, KNS)))(jnp.array(NEUTRAL)); assert np.isfinite(np.array(g)).all()
    h = 1e-4; x = np.array(NEUTRAL); y = x.copy(); y[1] += h; f = lambda q: np.array(formants_from_area(*area_function(jnp.array(q), KNS))); assert np.allclose((f(y) - f(x)) / h, np.array(g)[:, 1], rtol=.02)
def test_session_round_trip(tmp_path):
    from people.session import write, fit_folders; from people.talker import Talker, pulse_session, ramp_session
    q = Talker(drift=.005, noise=.005, wobble=.002); write(tmp_path / 'a', q, np.r_[np.zeros(20), pulse_session(140, seed=3)]); write(tmp_path / 'b', q, ramp_session(), seed=1); p, _ = fit_folders([tmp_path / 'a', tmp_path / 'b'])
    assert abs(p['gA'] - q.gA) < .3 and abs(p['gS'] - q.gS) < 1 and abs(p['tauA'] - q.tauA) < .015 and abs(p['lam'] - q.lam) < .04
def test_folds_rise_with_pressure_and_tension():
    from vt.folds import steady; f = lambda ct, ps: steady(ct, .2, .6, ps)['f0']; assert f(.1, 9) > f(.1, 5) > 0 and f(.3, 7) > f(.1, 7) * 1.2
def test_lungs_follow_target():
    from vt.respiration import feedforward, simulate; t = np.full(400, 7.); U = np.full(400, 180.); P, V, _ = simulate(*feedforward(t, U, .005, 3.), U, .005, 3.); assert abs(P[50:] - 7).max() < .3 and .3 < V[0] - V[-1] < .4
def test_muscles_pull_the_right_way():
    from vt import muscles as M; q0 = M.REST; rest = np.array(M.run(jnp.full((200, 10), 0.), q0))[-1]; end = lambda **k: np.array(M.run(jnp.tile(jnp.array([k.get(s, 0.) for s in M.SH]), (200, 1)), q0))[-1] - rest
    assert abs(rest - np.array(q0)).max() < .05 and end(GGp=.3)[1] > .1 and end(GGp=.3)[2] > .1 and end(HG=.3)[2] < -.1 and end(SG=.3)[1] < -.05 and end(SG=.3)[2] > .1 and end(SL=.3)[4] > .1 and end(JO=.3)[0] > .1 and end(JC=.3)[0] < -.1


def test_facial_muscles():
    from control import muscle as C; M = C.M; y = jnp.r_[jnp.array(NEUTRAL)[:10], 0.]; a = C.posture_cmd(y)[:M.NM]
    assert float(jnp.abs(M.static(y[C.IQ], a)).max()) < .05                                   # a posture can be held
    go = jax.jit(jax.vmap(lambda u: jax.lax.scan(lambda s, _: (M.step(s, u), None), (M.REST, jnp.zeros(M.NQ), jnp.zeros(M.NM)), None, length=100)[0][0]))
    K = [None, 'OOP', 'RB', 'OOS', 'DLI']; R = go(jnp.stack([jnp.zeros(M.NM).at[M.SH.index(i)].set(.5) if i else jnp.zeros(M.NM) for i in K])); rest = lambda i: R[K.index(i)]
    r = rest(None); assert rest('OOP')[7] > r[7] + .3 and rest('RB')[8] > r[8] + .2 and rest('OOP')[8] < r[8]      # protrusion, spreading, corners in
    assert M.opening(rest('OOS')) < M.opening(r) and M.opening(rest('DLI')) > M.opening(r)       # closing and opening


def test_deformable_tongue():
    """At rest without activation nothing moves; the posterior genioglossus moves the tongue forward, the hyoglossus back and down, and no element folds."""
    from vt.hydrostat import build, reference, equilibrium, stiffness, total, Tissue, SH
    a = np.radians(np.linspace(215, 10, 40)); top = np.c_[-.2 + 2.6 * np.cos(a), -.4 + 2.4 * np.sin(a)]; u = np.linspace(0, 1, 15)[:, None]; under = top[-1] + u * np.array([-.5, -1.2]); m = build(top, under, np.array([1.6, -2.2]), np.array([-1.4, -2.9]), np.array([-5.4, 3.4])); m = m._replace(X=jnp.array(m.X, float), fib=jnp.array(m.fib, float), out=jnp.array(m.out, float)); ref = tuple(map(jnp.array, reference(m.X, m.quad))); fix = jnp.concatenate([m.jaw, m.hyo]); t = Tissue(); f = lambda q: np.array(equilibrium(m, ref, jnp.array(q), t, m.X, m.X[fix], fix, None, 20)[0]); one = lambda n, v: np.eye(len(SH))[SH.index(n)] * v
    X0 = np.array(m.X); assert abs(f(np.zeros(len(SH))) - X0).max() < 1e-6
    x = f(one('GGp', .1)); y = f(one('HG', .1)); mid = np.array(m.top)[6:12]; assert (x - X0)[mid, 0].mean() > .05 and (y - X0)[mid, 0].mean() < -.05 and reference(x, m.quad)[1].min() > 0 and reference(y, m.quad)[1].min() > 0
    q = jnp.full(len(SH), .1); H = jax.hessian(lambda v: total(v.reshape(-1, 2), m, ref, q, t))(m.X.reshape(-1)); assert abs(H - stiffness(m.X, m, ref, q, t)).max() < 1e-6 * abs(H).max()


def test_neck_muscles():
    """The smallest activations for a posture hold it, and the ranges contain them."""
    from vt import neck as N; x = np.array([.4, .2, -.1, .15, .05]); f = N.need(x, 0 * x, 0 * x); a = N.least(f)[0]; assert abs(N.A @ a - f).max() < .01
    s = (jnp.array(x), jnp.zeros(5), jnp.array(a))
    for _ in range(100): s = N.step(s, jnp.array(a))
    r = N.ranges(f); assert abs(np.array(s[0]) - x).max() < .02 and (r[:, 0] - .03 <= a).all() and (a <= r[:, 1] + .03).all()
def test_airway_of_the_deformable_tongue():
    from vt.airway import tract, FIT; from vt.acoustics import formants_from_area as ff; q = np.load('results/tongue_net.npz'); P = jnp.array(q['m0'].reshape(-1, 2)[:21]); f = lambda d: ff(*tract(P + jnp.array([0., d]), .7, 0., jnp.array([1., 0.]))[0])
    a, b = np.array(f(0.)), np.array(f(.3)); assert 250 < a[0] < 900 and a[1] > a[0] + 200 and b[0] < a[0] and np.isfinite(np.array(jax.jacfwd(f)(0.))).all()          # a higher tongue lowers F1

def test_sound_in_time():
    """A plain tube resonates where it should, a closure stops the sound at the lips and builds up pressure, and its release is loud."""
    from vt import timedomain as td; from vt.folds import Larynx
    T = 80; A = np.full((T, 42), 3.); L = np.tile(np.r_[np.full(3, .6), np.full(39, 15.2 / 39)], (T, 1)); an = Larynx(kt=.5, muc=2500., mub=5000., L0=1.8); one = np.ones(T)
    y, o = td.synth(A, L, 7 * one, .2 * one, .045 * one, 0 * one, an, full=True); from scipy import signal
    f, P = signal.welch(y[2000:], td.FS, nperseg=512, nfft=4096); H = 10 * np.log10(np.convolve(P, np.hanning(41) / 20, 'same')); w = (f > 900) & (f < 2000); assert abs(f[w][H[w].argmax()] - 1480) < 160
    A2 = A.copy(); A2[40:60, 34] = 0.; ga = .045 * one; ga[38:66] = .2; y, o = td.synth(A2, L, 7 * one, .2 * one, ga, 0 * one, an, full=True); r = td.SRT * 5 // 1000
    assert o[52 * r:58 * r, 4].mean() > 4.5 * 980 and abs(o[45 * r:55 * r, 0]).max() < 1. and np.std(y[60 * 80:61 * 80 + 40]) > 5 * np.std(y[50 * 80:56 * 80])
