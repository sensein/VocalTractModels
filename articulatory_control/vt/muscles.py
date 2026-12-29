"""Jaw and tongue moved by muscles instead of position commands.

Five coordinates of the tract model (jaw opening, tongue body x and y relative to the jaw, tongue tip x and y relative to the body) are masses
on passive springs. Ten muscles pull along lines set by their attachments, measured on the film where bone is visible (chin, hyoid) and
estimated where it is not (styloid). Force grows with activation and with stretch, and falls with shortening speed. The tongue body is a rigid
disk here, so the way real tongue tissue keeps its volume enters only as a fixed sideways part of the pull (`squeeze`). Tongue mass (160 g)
is from the tongue model of Gérard, Wilhelms-Tricarico, Perrier, and Payan (arXiv physics/0606148), and force size (up to 4 N per tongue muscle) is set to be of the order of theirs (1 to 4 N).
Units: cm, g, s; forces in N (1 N = 1e5 dyn)."""
import jax, jax.numpy as jnp, numpy as np; from .geometry import *
MUS = ['Genioglossus, posterior', 'Genioglossus, anterior', 'Styloglossus', 'Hyoglossus', 'Mylohyoid', 'Superior longitudinal', 'Inferior longitudinal', 'Transverse', 'Jaw closers', 'Jaw openers']
SH = ['GGp', 'GGa', 'SG', 'HG', 'MH', 'SL', 'IL', 'TV', 'JC', 'JO']
MASS = jnp.array([200., 160., 160., 15., 15.])                                    # g
KP = jnp.array([1.0, .8, .8, .5, .5])                                             # passive stiffness, N per cm
BP = 2 * .8 * jnp.sqrt(KP * 1e5 * MASS) / 1e5                                     # passive damping, 0.8 of critical
FMAX = jnp.array([4., 4., 4., 4., 4., 1.5, 1.5, 1.5, 8., 8.])
REST = jnp.array([.6, -.45, -.15, 0., .15])                                       # median posture of the film
CHIN, HYO, STY = jnp.array([2.5, -1.8]), jnp.array([-1.6, -3.9]), jnp.array([-4.8, 5.0])
INS = jnp.array([[-2.2, -1.0], [1.2, 2.1], [-.5, 1.5], [-.8, .5]])                # insertions relative to the center of the tongue body
SQ = jnp.array([[0., .7], [-.35, 0.], [0., 0.], [-.3, 0.]])                       # squeeze
VMAX = 40.                                                                        # cm/s
TAU = .025
def lines(q, lh=0., an=KNS):
    """Unit pulls (4, 2) and lengths of the extrinsic tongue muscles."""
    ja = q[0] - .7; c = jnp.array([an.c0x + q[1] - .15 * ja, an.c0y + q[2] - .5 * ja]); o = jnp.stack([CHIN - jnp.array([.15 * ja, 1. * ja]), CHIN - jnp.array([.15 * ja, 1. * ja]), STY, HYO + jnp.array([0., lh])]); d = o - (c + INS); l = jnp.linalg.norm(d, axis=1); u = d / l[:, None] + SQ; return u / jnp.linalg.norm(u, axis=1)[:, None], l
_, L0 = lines(REST)
def forces(q, v, a, lh=0., an=KNS):
    """Force on each coordinate (N) from the ten muscles."""
    u, l = lines(q, lh, an); ld = (u @ v[1:3]) * -1; gain = lambda s, sd: jnp.clip(1 + 2. * s, .1, 1.8) * jnp.clip(1 + sd / VMAX, .1, 1.5); F = a[:4] * FMAX[:4] * gain((l - L0) / L0, ld); f = u.T @ F; dq = q - REST
    mh = a[4] * FMAX[4] * gain(-dq[2] / 3., -v[2]); sl = a[5] * FMAX[5] * gain(-dq[4] / 3., -v[4]); il = a[6] * FMAX[6] * gain(dq[4] / 3., v[4]); tv = a[7] * FMAX[7] * gain(-dq[3] / 3., -v[3]); jc = a[8] * FMAX[8] * gain(dq[0] / 3., v[0]); jo = a[9] * FMAX[9] * gain(-dq[0] / 3., -v[0])
    return jnp.array([jo - jc, f[0], f[1] + mh, tv - .35 * (sl + il), sl - il])
def contact(q, an=KNS):
    """Push of the palate on the tongue body where the disk would pass it."""
    ja = q[0] - .7; c = jnp.array([an.c0x + q[1] - .15 * ja, an.c0y + q[2] - .5 * ja]); th = jnp.deg2rad(jnp.arange(80., 176., 8.)); d = jnp.stack([jnp.cos(th), jnp.sin(th)], 1); w = -an.phar_x + (an.pal_y[0] + an.phar_x) * jnp.clip((jnp.pi - th) / (jnp.pi / 2), 0, 1); b = d @ c; r = b + jnp.sqrt(jnp.maximum(an.body_r ** 2 - (c @ c - b ** 2), 1e-3)); p = 3. * .05 * jax.nn.softplus((r - w - .15) / .05); return -(d * p[:, None]).sum(0) / 3
def step(s, a_cmd, load=0., dt=.005, sub=4, lh=0.):
    q, v, a = s; h = dt / sub
    def f(c, _):
        q, v, a = c; a = a + h / TAU * (a_cmd - a); F = forces(q, v, a, lh) - KP * (q - REST); F = F.at[1:3].add(contact(q)); v = (v + h * (F + load) * 1e5 / MASS) / (1 + h * BP * 1e5 / MASS); return (q + h * v, v, a), None
    s, _ = jax.lax.scan(f, (q, v, a), None, length=sub); return s
def run(A, q0, load=None, lh=None):
    """Activations (T, 10) -> coordinates (T, 5)."""
    T = len(A); load = jnp.zeros((T, 5)) if load is None else load; lh = jnp.zeros(T) if lh is None else lh; return jax.lax.scan(lambda s, x: (lambda n: (n, n[0]))(step(s, x[0], x[1], lh=x[2])), (q0, jnp.zeros(5), A[0]), (A, load, lh))[1]
