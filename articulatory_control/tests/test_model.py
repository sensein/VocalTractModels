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
