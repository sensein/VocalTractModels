"""Midsagittal vocal tract geometry (cm), after Mermelstein (1973) and
Rubin, Baer, & Mermelstein (1981).

Written from scratch so that every wall and articulator can be replaced by a
tracing of the film speaker, and so that all outputs are differentiable (JAX).

x is forward (toward the lips), y is up. The grid is fixed to the maxilla:
horizontal lines through the pharynx, polar lines through the bend, vertical
lines through the oral cavity, then two lip sections.

Articulator vector (13): see NAMES. Oral articulators are in cm relative to a
neutral, schwa-like posture. `UL`, `LL` are closing movements.
"""
import pathlib; import jax, jax.numpy as jnp, numpy as np
from typing import NamedTuple
jax.config.update("jax_enable_x64", True)

NAMES = ["JA", "TBx", "TBy", "TTx", "TTy", "UL", "LL", "LP", "VEL", "LH", "GA", "F0", "PS"]
IDX = {n: i for i, n in enumerate(NAMES)}
N_ORAL = 10
#               JA   TBx   TBy   TTx   TTy   UL    LL    LP   VEL  LH   GA    F0   PS
NEUTRAL = np.array([0.7, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0, 0.045, 110., 8.0])
LO = np.array([0.1, -1.5, -1.3, -1.0, -1.2, -0.3, -0.5, 0.0, 0.0, -1.0, 0.02, 70., 0.0])
HI = np.array([1.8, 1.8, 1.5, 0.8, 2.2, 0.7, 1.3, 1.2, 0.8, 0.8, 0.40, 200., 12.0])
# scale used to weigh articulators against each other (roughly the range in speech)
SCALE = np.array([0.5, 0.8, 0.8, 0.5, 0.8, 0.25, 0.4, 0.4, 0.3, 0.4, 0.08, 20., 2.0])

class Anatomy(NamedTuple):
    """Speaker constants. Values are a generic adult male; to be replaced by film tracings."""
    phar_x: float = -3.5        # posterior pharyngeal wall
    glottis_y: float = -7.0
    pal_x: tuple = (0.0, 1.2, 2.3, 3.2, 3.6, 4.0)
    pal_y: tuple = (3.35, 3.30, 3.00, 2.40, 1.95, 1.60)
    body_r: float = 2.1
    c0x: float = -0.05
    c0y: float = 0.30
    lip_len: float = 0.8
    ph_b: float = 1.0           # scale of the lateral pharyngeal width
    oral_b: float = 1.0         # scale of the oral width-to-area rules
    tip_x: float = 0.0          # resting tongue tip offset
    tip_y: float = 0.0
    epi_len: float = 1.8        # epilaryngeal tube
    epi_area: float = 0.5
    epi_x: float = -2.3         # anterior wall just above the epilarynx
    epi_k: float = 0.10         # share of tongue-body advancement passed to the lower root
    shape: float = 0.0          # 1: this speaker's own tongue shape (film/tongue_shape.py) is added to the disk and blade
    lip_sp: float = 0.0         # spreading of the lip corners (cm), set by the facial muscles; 0 in the position-command model

GEN = Anatomy()
# Film speaker: walls, palate, tongue radius, and lower root measured on the film at 28 px/cm (film/scale_check.py). In the average of
# frames aligned on the larynx the glottis lies near -7.3 cm, the same as the value fitted to the formants
KNS = Anatomy(phar_x=-4.18, pal_x=(0., .8, 1.4, 2., 2.6, 3.2, 3.6, 4.), pal_y=(3.59, 3.45, 3.17, 2.66, 2.15, 1.78, 1.56, 1.50), body_r=2.45, c0x=-0.10, c0y=0.0, epi_x=-2.75, epi_k=0.6,
              # next line: mean of the two half-film fits in film/formants_from_film.py
              glottis_y=-7.30, epi_area=0.64, ph_b=0.87, oral_b=0.98, lip_len=1.17, shape=1.)
N_PH, N_POL, N_FR, N_LIP = 16, 9, 12, 2
NSEC = N_PH + N_POL + N_FR + N_LIP
BETA = 0.04

def _sp(w, b=BETA): return b * jax.nn.softplus(w / b)
def _smax(a, b, k=0.12): return k * jnp.logaddexp(a / k, b / k)

def tongue(x, an=GEN):
    """Tongue body centre and tip position in head coordinates."""
    ja = x[0] - 0.7
    c = jnp.array([an.c0x + x[1] - 0.15 * ja, an.c0y + x[2] - 0.50 * ja])
    t = c + jnp.array([3.15 + an.tip_x + x[3], 0.65 + an.tip_y + x[4] - 0.45 * ja])
    return c, t

def shape_terms(x, Q):
    """Constant, linear, and quadratic terms of the jaw, tongue body, and tip, held within the range seen on the film."""
    z = jnp.clip((x[:5] - Q['mu']) / Q['sd'], Q['lo'], Q['hi']); i, j = np.triu_indices(4); return jnp.concatenate([jnp.ones(1), z, z[1:][i] * z[1:][j]])
_f = pathlib.Path(__file__).parents[1] / 'results/tongue_shape.npz'; SHAPE = {k: np.array(v) for k, v in np.load(_f).items()} if _f.exists() else dict(mu=np.zeros(5), sd=np.ones(5), lo=np.zeros(5), hi=np.zeros(5), B=np.zeros((16, 37)))

def widths(x, an=GEN):
    """Signed sagittal widths on each gridline (negative = tissue overlap)."""
    c, t = tongue(x, an)
    r = an.body_r
    y_g = an.glottis_y + x[9]
    # --- pharynx: horizontal lines from the top of the epilarynx to y = 0
    y0 = y_g + an.epi_len
    yp = y0 + (0.0 - y0) * (jnp.arange(N_PH) + 0.5) / N_PH
    rel = (yp - c[1]) / r
    back = c[0] - r * jnp.sqrt(_sp(1 - rel ** 2, 0.02) + 1e-6)
    yj = c[1] - 0.75 * r                      # junction of root line and tongue circle
    xj = c[0] - r * jnp.sqrt(1 - 0.75 ** 2)
    f = jnp.clip((yp - y0) / (yj - y0), 0, 1)
    root = an.epi_x + an.epi_k * x[1] + (xj - an.epi_x - an.epi_k * x[1]) * f
    s = jax.nn.sigmoid((yp - yj) / 0.15)
    w_ph = (s * back + (1 - s) * root) - an.phar_x
    # --- bend: polar lines about the origin, 180 deg to 90 deg
    th = jnp.pi - (jnp.arange(N_POL) + 0.5) / N_POL * jnp.pi / 2
    d = jnp.stack([jnp.cos(th), jnp.sin(th)], 1)
    outer = -an.phar_x + (an.pal_y[0] + an.phar_x) * (jnp.arange(N_POL) + 0.5) / N_POL
    b = d @ c; perp2 = jnp.sum(c ** 2) - b ** 2
    inner = b + jnp.sqrt(_sp(r ** 2 - perp2, 0.05) + 1e-6)
    velb = jnp.exp(-0.5 * ((th - jnp.deg2rad(135.)) / 0.35) ** 2)
    w_pol = outer - 0.35 * x[8] * velb - inner
    # --- oral: vertical lines from x = 0 to the incisors
    xf = 4.0 * (jnp.arange(N_FR) + 0.5) / N_FR
    pal = jnp.interp(xf, jnp.array(an.pal_x), jnp.array(an.pal_y))
    relx = (xf - c[0]) / r
    dome = c[1] + r * jnp.sqrt(_sp(1 - relx ** 2, 0.02) + 1e-6) - 3 * _sp(relx - 1, .05)
    xb = c[0] + 0.7 * r; yb = c[1] + r * jnp.sqrt(1 - 0.49)
    blade = yb + (t[1] - yb) * (xf - xb) / (t[0] - xb)
    blade = blade - 6.0 * _sp(xf - t[0] - 0.15, 0.06) - 6.0 * _sp(xb - xf, 0.06)
    floor = 0.75 - (x[0] - 0.7)
    top = _smax(_smax(dome, blade), floor)
    w_fr = pal - top
    # --- lips
    s_l = 0.35 + x[0] - x[6] - x[5]
    w = jnp.concatenate([w_ph, w_pol, w_fr]) + an.shape * (shape_terms(x, SHAPE) @ SHAPE['B'])
    w = jnp.concatenate([w, jnp.full(N_LIP, s_l)])
    return w

def area_function(x, an=GEN):
    """(areas, lengths) of NSEC + 3 sections, glottis to lips. Width-to-area
    rules by region follow Rubin et al. (1981)."""
    return areas(widths(x, an), an.glottis_y + x[9] + an.epi_len, x[7], an)

def areas(w, y0, p, an=GEN):
    """Areas and lengths from signed widths on the gridlines, height of the epilarynx top, and lip protrusion."""
    wp = _sp(w)
    i = 0
    b_ax = an.ph_b * jnp.linspace(1.6, 3.0, N_PH)
    a_ph = jnp.pi / 4 * wp[:N_PH] * b_ax; i = N_PH
    a_po = an.oral_b * 2.0 * wp[i:i + N_POL] ** 1.5; i += N_POL
    wf = wp[i:i + N_FR]; i += N_FR
    hard = 1.6 * wf ** 1.5
    alv = 1.5 * wf + 1.5 * _sp(wf - 0.5, .05) + 2 * _sp(wf - 2, .05)
    xf = 4.0 * (jnp.arange(N_FR) + 0.5) / N_FR
    g = jax.nn.sigmoid((xf - 2.7) / 0.2)
    a_fr = an.oral_b * ((1 - g) * hard + g * alv)
    sl = wp[i]
    width = 0.6 + _sp(2 + 1.5 * (w[i] - p + an.lip_sp) - 0.6, 0.1)
    a_li = jnp.pi / 4 * sl * width * jnp.ones(N_LIP)
    A = jnp.concatenate([jnp.full(3, an.epi_area), a_ph, a_po, a_fr, a_li])
    # mean-line lengths
    l_ph = -y0 / N_PH
    rad = 0.5 * (-an.phar_x + an.body_r) + 0.05
    l_po = rad * jnp.pi / 2 / N_POL
    L = jnp.concatenate([jnp.full(3, an.epi_len / 3), jnp.full(N_PH, l_ph), jnp.full(N_POL, l_po),
                         jnp.full(N_FR, 4.0 / N_FR), jnp.full(N_LIP, (an.lip_len + p - 0.4 * an.lip_sp) / N_LIP)])
    return A, L

# section ranges used for constriction ("tract variable") read-outs
_o = 3
R_PH = slice(_o, _o + N_PH)
R_DO = slice(_o + N_PH + 3, _o + N_PH + N_POL + 5)     # velar-palatal, tongue dorsum
R_TT = slice(_o + N_PH + N_POL + 7, _o + N_PH + N_POL + N_FR)   # alveolar, tongue tip
R_LI = slice(_o + N_PH + N_POL + N_FR, _o + NSEC)

def _smin(v, k=0.05): return -k * jax.nn.logsumexp(-v / k) + k * jnp.log(1.0)

def constrictions(x, an=GEN):
    """Signed constriction degrees: lips, tongue tip, dorsum, pharynx (cm)."""
    w = widths(x, an); _, t = tongue(x, an)
    o = 3
    # tongue tip: distance of the tip itself from the palate (the mouth floor is not a constrictor)
    tip = jnp.interp(jnp.clip(t[0], 0., 3.95), jnp.array(an.pal_x), jnp.array(an.pal_y)) - t[1]
    return jnp.stack([w[-1],
                      tip,
                      _smin(w[R_DO.start - o:R_DO.stop - o]),
                      _smin(w[R_PH.start - o:R_PH.stop - o])])

def outline(x, an=GEN):
    """Points for drawing (inner and outer walls)."""
    w = np.asarray(widths(x, an)); y0 = an.glottis_y + float(x[9]) + an.epi_len
    yp = y0 - y0 * (np.arange(N_PH) + .5) / N_PH
    th = np.pi - (np.arange(N_POL) + .5) / N_POL * np.pi / 2
    out = -an.phar_x + (an.pal_y[0] + an.phar_x) * (np.arange(N_POL) + .5) / N_POL
    xf = 4.0 * (np.arange(N_FR) + .5) / N_FR; pal = np.interp(xf, an.pal_x, an.pal_y)
    O = np.r_[np.c_[np.full(N_PH, an.phar_x), yp], np.c_[out * np.cos(th), out * np.sin(th)], np.c_[xf, pal]]
    I = np.r_[np.c_[an.phar_x + w[:N_PH], yp],
              np.c_[(out - w[N_PH:N_PH + N_POL]) * np.cos(th), (out - w[N_PH:N_PH + N_POL]) * np.sin(th)],
              np.c_[xf, pal - w[N_PH + N_POL:N_PH + N_POL + N_FR]]]
    return O, I
