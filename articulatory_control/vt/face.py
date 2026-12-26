"""Lips moved by facial muscles, joined to the jaw and tongue muscles of vt/muscles.py.

Nine coordinates: the five of vt/muscles.py, then upper lip (down), lower lip (up, relative to the jaw), protrusion of both lips, and spreading of the
corners. Seven facial muscles act on the last four. The orbicularis oris is split as in the lip simulations of Nazari and colleagues: its
peripheral part pushes the lips forward and draws the corners in, and its marginal part, upper and lower, closes them. The marginal part is a ring, so its
force grows as the lips part, and it pulls on the jaw as well as on both lips. The mentalis lifts and protrudes the lower lip, the levator labii superioris
lifts the upper lip, the depressor labii inferioris lowers the lower lip, and the risorius with the buccinator draws the corners out and back.
Directions follow anatomy. Force, stiffness, and mass are set to plausible orders of size, not measured; only their ratios shape the results."""
import jax, jax.numpy as jnp, numpy as np; from . import muscles as M; from .geometry import KNS
MUS = M.MUS + ['Orbicularis oris, peripheral', 'Orbicularis oris, marginal upper', 'Orbicularis oris, marginal lower', 'Mentalis', 'Levator labii superioris', 'Depressor labii inferioris', 'Risorius and buccinator']
SH = M.SH + ['OOP', 'OOS', 'OOI', 'MEN', 'LLS', 'DLI', 'RB']; NM, NQ = 17, 9
COORD = ['Jaw', 'Tongue front-back', 'Tongue height', 'Tip front-back', 'Tip height', 'Upper lip', 'Lower lip', 'Protrusion', 'Spreading']
LF = jnp.array([.8, .8, 1., .6, .5, .6, .6])                                      # largest force, N
LK = jnp.array([.50, .35, .35, .35]); LM = jnp.array([12., 15., 25., 12.])        # N per cm, g
LB = 2 * .9 * jnp.sqrt(LK * 1e5 * LM) / 1e5; LR = jnp.array([0., 0., .1, 0.]); S0 = .9; KRING, KCON = .03, .5     # S0: lip opening at rest, cm
#                  UL    LL   LP   SP
DIR = jnp.array([[.10, .10, 1., -.5], [0., 0., 0., 0.], [0., 0., 0., 0.], [0., 1., .3, 0.], [-1., 0., 0., 0.], [0., -1., 0., 0.], [0., 0., -.4, 1.]])
MASS = jnp.r_[M.MASS, LM]; KP = jnp.r_[M.KP, LK]; BP = jnp.r_[M.BP, LB]; REST = jnp.r_[M.REST, LR]
def opening(q): return .35 + q[0] - q[6] - q[5]
def lip_forces(q, v, a, passive=True):
    """Force (N) of the facial muscles, and of the stretched and touching lips, on all nine coordinates."""
    s, sd = opening(q), v[0] - v[6] - v[5]; r = q[5:] - LR; g = lambda l, ld: jnp.clip(1 + .35 * l, .2, 2.) * jnp.clip(1 + ld / 40., .1, 1.5); ring = g(s - S0, sd); F = a * LF
    len_ = -DIR @ r; vel = -DIR @ v[5:]; f = (F * jnp.clip(1 + .5 * len_, .2, 1.8) * jnp.clip(1 + vel / 40., .1, 1.5)) @ DIR
    up, lo = F[1] * ring, F[2] * ring; both = .25 * (up + lo) + (KRING * (s - S0) - KCON * .03 * jax.nn.softplus(-s / .03) if passive else 0.)      # part of the ring's pull is shared by the two lips
    return jnp.concatenate([jnp.array([-(.75 * lo + both), 0., 0., 0., 0.]), f + jnp.array([.75 * up + both, .75 * lo + both, 0., 0.])])
def forces(q, v, a, lh=0., an=KNS): return jnp.r_[M.forces(q[:5], v[:5], a[:10], lh, an), jnp.zeros(4)] + lip_forces(q, v, a[10:])
def static(q, a, an=KNS): return (forces(q, jnp.zeros(NQ), a, 0., an) - KP * (q - REST)).at[1:3].add(M.contact(q[:5], an))
def pull(q, v=None, an=KNS): return jax.jacfwd(lambda a: forces(q, jnp.zeros(NQ) if v is None else v, a, 0., an))(jnp.zeros(NM))
def step(s, a_cmd, load=0., dt=.005, sub=5, lh=0.):
    q, v, a = s; h = dt / sub
    def f(c, _): q, v, a = c; a = a + h / M.TAU * (a_cmd - a); F = forces(q, v, a, lh) - KP * (q - REST); F = F.at[1:3].add(M.contact(q[:5])); v = (v + h * (F + load) * 1e5 / MASS) / (1 + h * BP * 1e5 / MASS); return (q + h * v, v, a), None
    s, _ = jax.lax.scan(f, (q, v, a), None, length=sub); return s
