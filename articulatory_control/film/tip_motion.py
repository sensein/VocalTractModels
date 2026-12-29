"""The shape of the tongue tip from its motion. The tip's tissue moves together, while teeth, palate, and film grain do not, so frames are combined in
the tip's own coordinates: one brightness picture of the tip for each closure (approach, hold, release), and for every frame its own position, angle,
bend, and brightness. The picture gets sharper with every frame, and the fast movement stays in the numbers of each frame.
A frame that is left out is predicted from the picture made without it."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, jax, jax.numpy as jnp; from jax.scipy.ndimage import map_coordinates as mc
X0, Y0 = 90, 0; U, V = np.meshgrid(np.arange(-62., 27.), np.arange(-26., 33.)); GR = jnp.array(np.stack([U, V], -1)); SH = U.shape
def place(p, g=GR):
    """Tip coordinates (u along the tongue, v downward) to pixels: position, angle, and a bend of the last 2 cm (curvature, 1/100 px)."""
    u, v = g[..., 0], g[..., 1]; c = p[3] * .01; s = jnp.where(jnp.abs(c) > 1e-6, c, 1e-6); a = s * u; x = jnp.sin(a) / s - v * jnp.sin(a); y = (1 - jnp.cos(a)) / s + v * jnp.cos(a); co, si = jnp.cos(p[2]), jnp.sin(p[2]); return jnp.stack([p[0] + co * x - si * y, p[1] + si * x + co * y], -1)
def above_air(k):
    """Brightness above the level of air at each place: tissue is positive everywhere, wherever the tongue usually lies. Places never seen with air are filled from their neighbors."""
    import cv2; G = np.load(f'{DATA}/single_s1.npy', mmap_mode='r'); Z = np.load(f'{DATA}/air.npz'); s = Z['seen'].astype('f4'); A = cv2.GaussianBlur(Z['A'] * s, (0, 0), 1.) / np.maximum(cv2.GaussianBlur(s, (0, 0), 1.), 1e-3); far = cv2.GaussianBlur(Z['A'] * s, (0, 0), 9.) / np.maximum(cv2.GaussianBlur(s, (0, 0), 9.), 1e-6); return np.array(G[k]) - np.where(cv2.GaussianBlur(s, (0, 0), 1.) > .15, A, far)
def patch(G, p): q = place(p); return mc(G, [q[..., 1] - Y0, q[..., 0] - X0], order=1, mode='nearest')
W0 = jnp.array(np.exp(-.5 * (np.maximum(np.abs(U + 14) - 30, 0) / 8) ** 2 - .5 * (np.maximum(np.abs(V - 5) - 17, 0) / 6) ** 2))
def match(G, T, p, w=W0):
    """1 minus the weighted correlation of a frame's patch with the picture."""
    a = patch(G, p); s = w.sum(); a = a - (a * w).sum() / s; b = T - (T * w).sum() / s; return 1 - (a * b * w).sum() / jnp.sqrt((a * a * w).sum() * (b * b * w).sum() + 1e-9)
def coarse(G, T, p, g, w): q = place(p, g); a = mc(G, [q[..., 1] - Y0, q[..., 0] - X0], order=1, mode='nearest'); s = w.sum(); a = a - (a * w).sum() / s; b = T - (T * w).sum() / s; return 1 - (a * b * w).sum() / jnp.sqrt((a * a * w).sum() * (b * b * w).sum() + 1e-9)
PR = jnp.array([14., 14., .5, 1.5])          # how far a frame may move from its first guess, px, radians, curvature
def seek(G, T, p0):
    """Best place of the tip in one frame: a coarse search, then descent."""
    D = jnp.stack(jnp.meshgrid(jnp.array([-6., -3., 0., 3., 6.]), jnp.array([-6., -3., 0., 3., 6.]), jnp.array([-.3, -.15, 0., .15, .3]), jnp.array([-.8, 0., .8]), indexing='ij'), -1).reshape(-1, 4); f = lambda p: match(G, T, p) + .02 * (((p - p0) / PR) ** 2).sum(); g2, T2, w2 = GR[::3, ::3], T[::3, ::3], W0[::3, ::3]; c = jax.lax.map(lambda d: coarse(G, T2, p0 + d, g2, w2) + .02 * ((d / PR) ** 2).sum(), D, batch_size=75); p = p0 + D[c.argmin()]; sc = jnp.array([1., 1., .02, .06])
    def it(s, i): p, m, v = s; g = jax.grad(f)(p) * sc; m = .8 * m + .2 * g; v = .95 * v + .05 * g * g; return (p - sc * .5 * (1 - i / 50) * (m / (1 - .8 ** (i + 1))) / jnp.sqrt(v / (1 - .95 ** (i + 1)) + 1e-12), m, v), None
    p = jax.lax.scan(it, (p, jnp.zeros(4), jnp.zeros(4)), jnp.arange(50.))[0][0]; return p, match(G, T, p)
norm = lambda a: (a - (a * W0).sum() / W0.sum()) / jnp.sqrt(((a - (a * W0).sum() / W0.sum()) ** 2 * W0).sum() / W0.sum() + 1e-9)
def group(G, P0, T0=None, rounds=5):
    """One closure: picture and places by turns. G (frames, rows, columns), P0 first guesses."""
    n = len(G); T = T0; P = P0; at = jax.vmap(patch); sk = jax.vmap(seek, (0, 0, 0)); 
    for r in range(rounds):
        A = jax.vmap(norm)(at(G, P)); S = A.sum(0); L = (S[None] - A) / (n - 1)          # each frame is placed on the picture made without it
        if r == 0 and T0 is not None: L = jnp.broadcast_to(T0, L.shape)
        P, e = sk(G, L, P); 
    A = jax.vmap(norm)(at(G, P)); return A.mean(0), P, 1 - e
group_ = jax.jit(group, static_argnames='rounds')
def first(Z, k):
    q = Z['P'][k]; t = q[39] - q[30]; return np.array([q[39, 0] - 6, q[39, 1] - 2, np.arctan2(t[1], t[0]), 0.])
def run(a):
    """One closure, 16 frames around its middle."""
    i, (c, n, a, b) = a; Z = np.load(f'{DATA}/tongue_free_all.npz'); m = (a + b) / 2 * 30.005 - 48; k = np.arange(16) + int(round(m)) - 7; k = np.minimum(k, len(Z['P']) - 1); T, P, r = group_(jnp.array(above_air(k)), jnp.array(np.stack([first(Z, q) for q in k]))); return i, c, n, k, *map(np.array, (T, P, r))
if __name__ == '__main__':
    from film.mark_sets import closures; from multiprocessing import get_context
    with get_context('spawn').Pool(4) as p: R = list(p.imap_unordered(run, list(enumerate(closures()))))
    out = {}
    for i, c, n, k, T, P, r in sorted(R, key=lambda q: q[0]): out[f'{i}_T'], out[f'{i}_P'], out[f'{i}_r'], out[f'{i}_k'] = T, P, r, k; print(i, c, n, k[0] + 48, 'agreement of each frame with the picture from the others', r.round(2))
    np.savez(f'{DATA}/tip_motion.npz', **out)
