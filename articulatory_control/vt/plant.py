"""Plant: articulator dynamics, aerodynamics, voicing, and acoustic read-outs.

Aerodynamics is a lumped low-frequency circuit (after Rothenberg, 1968;
Westbury & Keating, 1986; Stevens, 1998): subglottal pressure drives glottal
flow into a cavity with yielding walls, which empties through the oral
constrictions in series and through the velopharyngeal port. cgs units;
pressures are reported in cm H2O.
"""
import jax, jax.numpy as jnp, numpy as np
from typing import NamedTuple
from .geometry import *
from .geometry import _o
from .acoustics import formants_from_area, RHO, C
CMH2O = 980.0; MU = 1.86e-4
DT = 0.005; NSUB = 5
# natural frequencies (rad/s) of the critically damped articulators
#               JA  TBx TBy TTx TTy UL  LL  LP  VEL LH  GA  F0  PS
OMEGA = np.array([30, 28, 28, 42, 42, 42, 42, 30, 28, 18, 55, 30, 40.])

class Phys(NamedTuple):
    kw: float = 8.45e4      # wall stiffness per unit area, dyn/cm^3 (order of relaxed cheek)
    bw: float = 800.0       # wall resistance per unit area
    sfac: float = 1.25      # perimeter of an elliptic section relative to a circle
    p_on: float = 4000.     # transglottal pressure to start voicing (dyn/cm^2)
    p_off: float = 2000.    # to maintain voicing
    ga_v: float = 0.13      # largest glottal area that still allows voicing (cm^2)
PH = Phys()

def orifice(dP, A, rv):
    """Flow through a constriction with kinetic and viscous losses."""
    a = 1.1 * RHO / (2 * A ** 2)
    s = jnp.sign(dP)
    return s * (-rv + jnp.sqrt(rv ** 2 + 4 * a * jnp.abs(dP))) / (2 * a)

def orifice_areas(x, an=GEN): return orifices(*area_function(x, an))

def orifices(A, L):
    """Constrictions, volume, and surface behind the tightest one, from any area function."""
    A0 = jnp.maximum(A - 0.006, 1e-5)
    m = jnp.stack([jnp.min(A0[R_DO]), jnp.min(A0[R_TT]), A0[-1]])
    Ac = 1 / jnp.sqrt(jnp.sum(1 / m ** 2))
    # cavity behind the most constricted oral region
    pos = jnp.stack([_o + N_PH + N_POL // 2 + 0., _o + N_PH + N_POL + 9., _o + NSEC - 1.])
    w = 1 / m ** 2; edge = jnp.sum(w * pos) / jnp.sum(w)
    g = jax.nn.sigmoid((edge - jnp.arange(A.shape[0])) / 0.3)
    vol = jnp.sum(g * A * L); surf = jnp.sum(g * 2 * jnp.sqrt(jnp.pi * A) * L)
    return A, L, Ac, m, vol, surf

def aero(Vw, voi, Ag, Ps, Ac, Avp, surf, dV, ph=PH, dt=DT):
    """One control step of the pressure-flow circuit, implicit in oral pressure."""
    S = surf * ph.sfac; h = dt / NSUB
    An = 1 / jnp.sqrt(1 / jnp.maximum(Avp, 1e-5) ** 2 + 1 / 0.6 ** 2)
    rg = 12 * MU * 0.3 * 1.4 ** 2 / Ag ** 3
    rc = 8 * jnp.pi * MU * 0.6 / Ac ** 2; rn = 8 * jnp.pi * MU * 1.0 / An ** 2
    comp = 60. / (RHO * C ** 2)
    P = Ps * CMH2O
    def flows(p): return orifice(P - p, Ag, rg), orifice(p, Ac, rc), orifice(p, An, rn)
    def sub(car, _):
        Vw, p0 = car
        def f(p):
            ug, uc, un = flows(p)
            Vn = (Vw + h * S * p / ph.bw) / (1 + h * ph.kw / ph.bw)
            return ug - uc - un - dV / dt - (Vn - Vw) / h - comp * (p - p0) / h
        lo, hi = -3e4, 3e4
        def bis(c, _):
            l, u = c; m = 0.5 * (l + u); r = f(m)
            return (jnp.where(r > 0, m, l), jnp.where(r > 0, u, m)), None
        (lo, hi), _ = jax.lax.scan(bis, (jnp.array(lo), jnp.array(hi)), None, length=30)
        p = 0.5 * (lo + hi)
        Vn = (Vw + h * S * p / ph.bw) / (1 + h * ph.kw / ph.bw)
        return (Vn, p), p
    return sub, flows, P

def aero_step(Vw, p, voi, Ag, Ps, Ac, Avp, surf, dV, ph=PH, dt=DT):
    sub, flows, P = aero(Vw, voi, Ag, Ps, Ac, Avp, surf, dV, ph, dt)
    (Vw, p), _ = jax.lax.scan(sub, (Vw, p), None, length=NSUB)
    ug, uc, un = flows(p)
    pth = ph.p_on - (ph.p_on - ph.p_off) * voi
    drive = jax.nn.sigmoid((P - p - pth) / 150.) * jax.nn.sigmoid((ph.ga_v - Ag) / 0.008)
    voi = jnp.where(drive > 0.5, 1.0, 0.0)
    return Vw, p, voi, ug, uc, un

def init_state(x0, an=GEN):
    _, _, _, _, vol, _ = orifice_areas(jnp.asarray(x0), an)
    return dict(x=jnp.asarray(x0, float), v=jnp.zeros(13), Vw=jnp.array(0.), p=jnp.array(0.),
                voi=jnp.where(jnp.asarray(x0)[12] > 4, 1., 0.), vol=vol)

def art_step(x, v, u, load=0., dt=DT, omega=None):
    """Exact update of critically damped articulators for a constant command."""
    w = jnp.array(OMEGA) if omega is None else omega
    tgt = u + load / w ** 2          # load is an acceleration (cm/s^2)
    e = x - tgt; k = v + w * e; ex = jnp.exp(-w * dt)
    return tgt + (e + k * dt) * ex, (v - w * k * dt) * ex

def plant_step(st, u, load, an=GEN, ph=PH):
    x, v = art_step(st["x"], st["v"], u, load); return finish(st, x, v, an, ph)

def finish(st, x, v, an=GEN, ph=PH):
    """Airflow, voicing, and sound for articulators that have just moved to x with velocity v."""
    x_eff = x.at[10].set(jnp.maximum(x[10], 0.01))
    A, L, Ac, m, vol, surf = orifice_areas(x_eff, an)
    Vw, p, voi, ug, uc, un = aero_step(st["Vw"], st["p"], st["voi"], x_eff[10], x[12], Ac, x[8], surf, vol - st["vol"], ph)
    F = formants_from_area(A, L)
    c = constrictions(x_eff, an)
    dPg = x[12] * CMH2O - p
    # source levels: voicing ~ dPg^1.5; turbulence ~ dP^1.5 A^0.5 (Stevens, 1971)
    av = voi * jnp.maximum(dPg, 0) ** 1.5 / 8000. ** 1.5
    af = jnp.maximum(p, 0) ** 1.5 * jnp.sqrt(jnp.where(Ac > 2e-4, Ac, 0.)) / 8000. ** 1.5
    ah = jnp.maximum(dPg, 0) ** 1.5 * jnp.sqrt(x_eff[10]) / 8000. ** 1.5
    out = dict(x=x, v=v, F=F, c=c, Ac=Ac, m=m, p=p / CMH2O, ug=ug, uc=uc, un=un, voi=voi, av=av, af=af, ah=ah, A=A, L=L)
    return dict(x=x, v=v, Vw=Vw, p=p, voi=voi, vol=vol), out

@jax.jit
def run_open(x0, U, loads):
    """Open-loop run: commands U (T x 13)."""
    def f(s, i): return plant_step(s, i[0], i[1])
    return jax.lax.scan(f, init_state(x0), (U, loads))[1]
