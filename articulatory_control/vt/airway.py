"""The airway beside the deformable tongue: widths on the gridlines of vt/geometry.py from the surface of the mesh, then areas, formants, and contact.

Each gridline is a ray from the outer wall inward, and its width ends at the first crossing with the tongue surface. Below the root the front border
runs down to the top of the larynx tube. In front of the tip it drops to the floor of the mouth. What the mesh does not have (epiglottis, hanging
velum, the difference between the wall of the model and the wall on the film) enters as a small linear correction per gridline, learned from the single items
(film/airway_fit.py). Everything is differentiable."""
import jax, jax.numpy as jnp, numpy as np, pathlib
from .geometry import *; from .geometry import areas, _smax, _smin; from .acoustics import formants_from_area
NG = N_PH + N_POL + N_FR; XFR = 4. * (jnp.arange(N_FR) + .5) / N_FR; TH = jnp.pi - (jnp.arange(N_POL) + .5) / N_POL * jnp.pi / 2; DP = jnp.stack([jnp.cos(TH), jnp.sin(TH)], 1)
def _first(a, b, off, along, axis_pos, sign, default):
    """First crossing of the segments a to b with one line: `off` is the signed distance of points from the line, `along` the place on it. The largest sign * place counts."""
    p, q = off(a), off(b); hit = (p * q <= 0) & (jnp.abs(p - q) > 1e-9); u = p / jnp.where(hit, p - q, 1.); s = along(a) + u * (along(b) - along(a)); ok = hit & axis_pos(s); v = jnp.where(ok, sign * s, -1e6); i = v.argmax(); return jnp.where(ok.any(), sign * v[i], default)
def lines(P, y0, ja, an=KNS):
    """Widths (N_PH + N_POL + N_FR) for the tongue surface P (n, 2), root to tip, the height y0 of the top of the larynx tube, and jaw opening."""
    a, b = P[:-1], P[1:]; yp = y0 - y0 * (jnp.arange(N_PH) + .5) / N_PH; root, tip = P[0], P[-1]
    ex = an.epi_x; low = ex + (root[0] - ex) * jnp.clip((yp - y0) / jnp.maximum(root[1] - y0, .1), 0, 1)
    ph = jax.vmap(lambda y, d: _first(a, b, lambda p: p[:, 1] - y, lambda p: p[:, 0], lambda s: s < .5, -1., d))(yp, low) - an.phar_x
    out = -an.phar_x + (an.pal_y[0] + an.phar_x) * (jnp.arange(N_POL) + .5) / N_POL; po = out - jax.vmap(lambda d: _first(a, b, lambda p: p[:, 0] * d[1] - p[:, 1] * d[0], lambda p: p @ d, lambda s: s > 0, 1., .5))(DP)
    top = jax.vmap(lambda x: _first(a, b, lambda p: p[:, 0] - x, lambda p: p[:, 1], lambda s: s > -9., 1., -9.))(XFR); top = jnp.where(XFR > tip[0], tip[1] - 6. * (XFR - tip[0]), top); floor = .75 - (ja - .7); pal = jnp.interp(XFR, jnp.array(an.pal_x), jnp.array(an.pal_y)); return jnp.concatenate([ph, po, pal - _smax(top, floor)])
_f = pathlib.Path(__file__).parents[1] / 'results/airway.npz'; FIT = {k: np.array(v) for k, v in np.load(_f).items()} if _f.exists() else None
def feats(w, tip, ja, lh): return jnp.array([1., w[:N_PH // 2].mean(), w[N_PH // 2:N_PH].mean(), w[N_PH:N_PH + 5].mean(), w[N_PH + 5:N_PH + N_POL].mean(), tip[0], tip[1], ja, lh])
def mend(w, tip, ja, lh, B, lo, hi):
    """Widths of the traced airway from those beside the tongue alone: for each line a linear function of its own width and the posture (B: lines, 10), held within the range of the items."""
    f = jnp.clip(feats(w, tip, ja, lh), lo, hi); v = w + B[:, :-1] @ f + B[:, -1] * jnp.clip(w, -.3, 3.); return jnp.maximum(v, jnp.minimum(w, .15))          # the correction alone never closes the airway
def tract(P, ja, lh, lips, an=KNS, fit=None):
    """Areas and lengths. lips: opening (cm), protrusion."""
    f = FIT if fit is None else fit; y0 = an.glottis_y + lh + an.epi_len; w = lines(P, y0, ja, an); w = w if f is None else mend(w, P[-1], ja, lh, f['B'], f['lo'], f['hi']); q = f['q'] if f is not None else jnp.array([0., an.epi_area, an.ph_b, an.oral_b, an.lip_len, 1.])
    return areas(jnp.concatenate([w, jnp.full(N_LIP, lips[0])]), y0 + q[0], jnp.maximum(lips[1] * q[5], .3 - q[4]), an._replace(epi_area=q[1], ph_b=q[2], oral_b=q[3], lip_len=q[4])), w
def formants(P, ja, lh, lips, an=KNS, fit=None): (A, L), w = tract(P, ja, lh, lips, an, fit); return formants_from_area(A, L)
