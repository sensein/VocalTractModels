"""A tongue that deforms: a finite element mesh of the midsagittal plane with muscles, for one speaker.

The tongue is a muscular hydrostat: its volume stays the same, not its midsagittal area. A model in one plane can only approximate that. Here every
element has a width across the plane, and the width follows from constant volume: where the midsagittal area grows, the tongue gets narrower.
`side` is the stiffness against that. Very large values give back plane strain (constant area), as in Perrier, Payan, Zandipour, and Perkell (2003).
The elements follow large deformations (neo-Hookean tissue), so that the tip can bend as in a /t/. Muscles are active tension along fibers in the
mesh; the ones that start outside the tongue also pull along a line to their bone. The transverse muscle pulls across the plane and makes the
midsagittal area grow; the verticalis pulls from top to bottom and widens the tongue.
What the plane can't show: grooves along the middle, bracing of the sides against the teeth, and the side channels of /l/ and /r/.
Units: cm, g, s; stress in kPa (1 kPa = 1e4 dyn/cm2)."""
import jax, jax.numpy as jnp, numpy as np
from typing import NamedTuple
MUS = ['Genioglossus, posterior', 'Genioglossus, anterior', 'Styloglossus', 'Hyoglossus', 'Verticalis, front', 'Verticalis, back', 'Transverse, front', 'Transverse, back', 'Superior longitudinal, front', 'Superior longitudinal, back', 'Inferior longitudinal', 'Mylohyoid']
SH = ['GGp', 'GGa', 'SG', 'HG', 'Vf', 'Vb', 'Tf', 'Tb', 'SLf', 'SLb', 'IL', 'MH']          # front and back parts of the inner muscles can act on their own, as in measured tongues
ACROSS = np.array([SH.index('Tf'), SH.index('Tb')])          # muscles that run across the plane
class Mesh(NamedTuple):
    X: jnp.ndarray          # nodes at rest (n, 2)
    quad: jnp.ndarray       # elements (m, 4), counterclockwise
    top: jnp.ndarray        # surface nodes, root to tip
    under: jnp.ndarray      # nodes under the tip, tip to floor
    jaw: jnp.ndarray        # nodes fixed to the jaw
    hyo: jnp.ndarray        # nodes fixed to the hyoid
    fib: jnp.ndarray        # muscle share and direction in each element: (muscle, m, 2)
    out: jnp.ndarray        # pulls from outside: rows of (muscle, node, bone x, bone y, share)
    mass: jnp.ndarray       # node masses, g per cm of width
class Tissue(NamedTuple):
    mu: float = 2.0         # shear stiffness, kPa (a third of Young's modulus of the tongue at rest, about 6 kPa)
    side: float = 6.0       # stiffness against a change of width, kPa
    act: float = 100.0      # active tension at full activation, kPa: 22 N per cm2 of muscle, with about half of the tissue belonging to one muscle
    stiff: float = 2.0      # added shear stiffness of a fully active element, times mu
    damp: float = 60.0      # viscous stress, Pa s ... scaled with the stiffness matrix
G_ = np.array([-1, 1]) / np.sqrt(3)
def shape(xi, eta):
    s = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]); return np.stack([.25 * s[:, 0] * (1 + s[:, 1] * eta), .25 * s[:, 1] * (1 + s[:, 0] * xi)], 1)
DN = np.stack([shape(a, b) for a in G_ for b in G_])          # four Gauss points
DC = np.stack([shape(a, b) for a in (-.9, .9) for b in (-.9, .9)])
def reference(X, quad):
    """Inverse Jacobians and areas at the Gauss points of every element at rest."""
    J = np.einsum('gna,enb->egba', DN, np.asarray(X)[np.asarray(quad)]); d = np.linalg.det(J); return np.linalg.inv(J), d
def pull(l):
    """Energy of a fiber of relative length l per unit of active tension: the tension is full from the rest length up, and falls to zero at 0.4 of it, because
    muscles pull less when they are short."""
    return jnp.where(l > 1, .3 + (l - 1), jnp.maximum(l - .4, 0.) ** 2 / 1.2)
def element(xe, iJ, d, fib, a, t):
    """Elastic and active energy (kPa cm2) of one element: node positions (4, 2), muscle shares and directions (muscle, 2), activations."""
    F = jnp.einsum('gna,nb->gba', DN, xe) @ iJ; J = jnp.linalg.det(F); J = jnp.where(J > .05, J, .05 * jnp.exp(J / .05 - 1)); lz = 1 / J; sh = jnp.sqrt((fib ** 2).sum(-1) + 1e-12); mu = t.mu * (1 + t.stiff * jnp.minimum(a @ sh, 1.))
    W = .5 * mu * ((F ** 2).sum((-1, -2)) + lz ** 2 - 3) + .5 * t.side * (lz - 1) ** 2; L = jnp.sqrt((jnp.einsum('gba,ka->kgb', F, fib) ** 2).sum(-1) + 1e-8); L = sh[:, None] * pull(L.at[ACROSS].set(lz * sh[ACROSS, None]) / sh[:, None])          # the transverse muscle runs across the plane
    return ((W + t.act * a @ L) * d).sum()
def points(x, m, a, t, pal=None):
    """Energy of single nodes: pulls toward bones (tension times length), and the palate."""
    k, n = m.out[:, 0].astype(int), m.out[:, 1].astype(int); B = m.out[:, 2:4]; l0 = jnp.sqrt(((m.X[n] - B) ** 2).sum(1)); E = (t.act * a[k] * m.out[:, 4] * l0 * pull(jnp.sqrt(((x[n] - B) ** 2).sum(1) + 1e-6) / l0)).sum(); return E + (0. if pal is None else 200. * (pal(x[m.top]) ** 2).sum())
def total(x, m, ref, a, t, pal=None): return jax.vmap(lambda e, i, d, f: element(x[e], i, d, f, a, t))(m.quad, *ref, jnp.swapaxes(m.fib, 0, 1)).sum() + points(x, m, a, t, pal)
def forces(x, m, ref, a, t, pal=None):
    """Gradient of the energy (2 n)."""
    n = len(m.X); g = jax.vmap(lambda e, i, d, f: jax.grad(element)(x[e], i, d, f, a, t))(m.quad, *ref, jnp.swapaxes(m.fib, 0, 1)); return (jnp.zeros((n, 2), g.dtype).at[m.quad].add(g) + jax.grad(points)(x, m, a, t, pal)).reshape(-1)
def stiffness(x, m, ref, a, t, pal=None):
    """Second derivative of the energy (2 n, 2 n), element by element."""
    n = len(m.X); h = jax.vmap(lambda e, i, d, f: jax.hessian(lambda v: element(v.reshape(4, 2), i, d, f, a, t))(x[e].reshape(-1)))(m.quad, *ref, jnp.swapaxes(m.fib, 0, 1)); i = (2 * m.quad[:, :, None] + jnp.arange(2)).reshape(-1, 8); K = jnp.zeros((2 * n, 2 * n), h.dtype).at[i[:, :, None], i[:, None, :]].add(h)
    q = jnp.stack([jax.jvp(lambda v: jax.grad(points)(v, m, a, t, pal), (x,), (jnp.zeros_like(x).at[:, c].set(1.),))[1] for c in (0, 1)], -1); r = 2 * jnp.arange(n); return K.at[r[:, None, None] + jnp.arange(2)[None, :, None], r[:, None, None] + jnp.arange(2)[None, None]].add(q)          # single nodes don't act on one another, so two directions give all their blocks
# ---- mesh and muscles from a traced contour
def untangle(P):
    """Moves the inner nodes so that every element is convex and as regular as the outline allows: shear and stretch over area, with a floor that shrinks."""
    from scipy.optimize import minimize; a, b = P.shape[:2]; n = np.arange(a * b).reshape(a, b); E = np.stack([n[:-1, :-1], n[1:, :-1], n[1:, 1:], n[:-1, 1:]], -1).reshape(-1, 4); free = np.zeros((a, b), bool); free[1:-1, 1:-1] = True; free = np.where(free.ravel())[0]; X = P.reshape(-1, 2).copy()
    @jax.jit
    def f(v, e): x = jnp.array(X).at[free].set(v.reshape(-1, 2)); J = jnp.einsum('gna,enb->egba', DC, x[E]); d = jnp.linalg.det(J); return ((J ** 2).sum((-1, -2)) / (d + jnp.sqrt(d ** 2 + 4 * e ** 2))).sum()
    g = jax.jit(jax.value_and_grad(f)); v = X[free].ravel()
    for e in (1e-2, 3e-3, 1e-3, 3e-4, 1e-4): v = minimize(lambda q: tuple(np.array(z, float) for z in g(jnp.array(q), e)), v, jac=True, method='L-BFGS-B', options=dict(maxiter=300)).x
    X[free] = v.reshape(-1, 2); return X.reshape(P.shape)
def build(top, under, gt, hyoid, styloid, nx=20, ny=6):
    """Mesh between the traced surface and the floor. top: root to tip; under: tip down and back along the underside; gt: genial tubercle on the jaw; hyoid.
    Coordinates in cm, y up. Columns run along the contour and are closer together toward the tip; rows from the floor to the surface."""
    at = lambda P, u: (lambda q: np.stack([np.interp(u * q[-1], q, P[:, i]) for i in (0, 1)], 1))(np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]); s = np.linspace(0, 1, nx + 1); u = 1 - (1 - s) ** 1.25; T = at(top, u); U = under[::-1]
    j = nx - 6; fl = np.vstack([hyoid, hyoid + .55 * (gt - hyoid) + [0, -.15], gt]); g = int(round(j * .72)); lo = np.vstack([at(fl, np.linspace(0, 1, g + 1)), at(np.vstack([gt, U[0]]), np.linspace(0, 1, j - g + 1))[1:], at(U, 1 - (1 - np.linspace(0, 1, nx - j + 1)) ** 1.15)[1:]]); lo[-1] = T[-1] + .07 * (U[-2] - U[-1]) / np.hypot(*(U[-2] - U[-1])); r = np.linspace(0, 1, ny + 1)
    P = lo[:, None] * (1 - r)[None, :, None] + T[:, None] * r[None, :, None]
    P = untangle(P)
    n = lambda a, b: a * (ny + 1) + b; E = np.array([[n(a, b), n(a + 1, b), n(a + 1, b + 1), n(a, b + 1)] for a in range(nx) for b in range(ny)]); X = P.reshape(-1, 2); S = np.array([[(a + .5) / nx, (b + .5) / ny] for a in range(nx) for b in range(ny)]); c = X[E].mean(1); along = (X[E[:, 1]] + X[E[:, 2]] - X[E[:, 0]] - X[E[:, 3]]) / 2; across = (X[E[:, 3]] + X[E[:, 2]] - X[E[:, 0]] - X[E[:, 1]]) / 2; un = lambda v: v / np.hypot(*v.T)[:, None]
    box = lambda v, a, b, w=.06: 1 / (1 + np.exp(-(v - a) / w)) / (1 + np.exp((v - b) / w)); s, r = S.T; to = lambda p: un(np.asarray(p) - c); f = np.zeros((len(MUS), len(E), 2)); d = SH.index
    f[d('GGp')] = to(gt) * (box(s, -.2, .42) * box(r, -.2, .85))[:, None]; f[d('GGa')] = to(gt) * (box(s, .45, .82) * box(r, -.2, .9))[:, None]; f[d('SG')] = un(along) * (.7 * box(s, .3, .95) * box(r, .35, .75))[:, None]; f[d('HG')] = to(hyoid) * (box(s, .28, .72) * box(r, .1, .85))[:, None]
    f[d('Vf')], f[d('Vb')] = (un(across) * (box(s, *q) * box(r, .1, .9))[:, None] for q in ((.66, .97), (.3, .66)))
    f[d('Tf')], f[d('Tb')] = (un(along) * (box(s, *q) * box(r, .15, .95))[:, None] for q in ((.66, .97), (.2, .66)))
    f[d('SLf')], f[d('SLb')] = (un(along) * (box(s, *q) * box(r, .82, 1.2, .03))[:, None] for q in ((.62, 1.2), (.1, .62)))
    f[d('IL')] = un(along) * (box(s, .55, 1.2) * box(r, -.2, .28, .05) + .8 * box(s, .1, .6) * box(r, .1, .4, .05))[:, None]; f[d('MH')] = un(along) * (box(s, -.2, .5) * box(r, -.2, .16, .02))[:, None]
    out = [(d('SG'), n(a, ny - 1), *styloid, .35 * w) for a, w in ((4, .5), (5, .8), (6, 1.), (7, 1.), (8, .8), (9, .5))]; _, D = reference(X, E); m = np.zeros(len(X)); np.add.at(m, E.ravel(), np.repeat(D.sum(1) / 4 * 1.04, 4)); jaw = [n(g, 0), n(g - 1, 0), n(g + 1, 0)]; hyo = [n(0, 0), n(1, 0)]
    return Mesh(*map(jnp.array, (X, E, [n(a, ny) for a in range(nx + 1)], [n(a, 0) for a in range(nx, j - 1, -1)], jaw, hyo, f, np.array(out, float), m)))
def equilibrium(m, ref, a, t, x, xf, fix, pal=None, n=12):
    """Shape at rest for constant activations: Newton steps from x with the fixed nodes at xf, with several amounts of damping, of which the best is
    taken. Returns the shape, the stiffness, and the force left."""
    N = len(m.X); F2 = jnp.repeat(jnp.ones(N).at[fix].set(0.), 2); v0 = x.at[fix].set(xf).reshape(-1); f = lambda v: total(v.reshape(-1, 2), m, ref, a, t, pal); g = lambda v: forces(v.reshape(-1, 2), m, ref, a, t, pal); H = lambda v: stiffness(v.reshape(-1, 2), m, ref, a, t, pal) * F2[:, None] * F2[None] + jnp.diag(1 - F2); LAM = jnp.array([.01, 3., 60., 1000.]); LS = jnp.array([1., .5, .2])
    def it(v, _):
        G = g(v) * F2; K = H(v); D = jax.vmap(lambda l: jnp.nan_to_num(-jnp.linalg.solve(K + l * jnp.diag(F2), G)))(LAM); D = D * jnp.minimum(1., .25 / (jnp.abs(D).max(1) + 1e-12))[:, None]; V = jnp.concatenate([v[None], v + (LS[None, :, None] * D[:, None]).reshape(-1, 2 * N)]); e = jax.vmap(f)(V); return V[jnp.argmin(jnp.where(jnp.isfinite(e), e, 1e9))], None
    v = jax.lax.scan(it, v0, None, length=n)[0]; return v.reshape(-1, 2), H(v), jnp.abs(g(v) * F2).max()
def response(m, ref, a, t, x, K, fix, pal=None):
    """Change of the resting shape per unit of each activation (2 n, muscles)."""
    N = len(m.X); F2 = jnp.repeat(jnp.ones(N).at[fix].set(0.), 2); B = jax.jacfwd(lambda q: forces(x, m, ref, q, t, pal))(a); return -jnp.linalg.solve(K + 1e-3 * jnp.eye(2 * N), B * F2[:, None])
