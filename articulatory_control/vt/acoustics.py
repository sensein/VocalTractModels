"""Vocal tract acoustics.

formants(): eigenfrequencies of the discretized lossless horn equation, closed
at the glottis and open at the lips with an end correction; the yielding walls
enter through the closed-tract resonance (F^2 = F0^2 + FW^2 * low-frequency
factor). Differentiable, used by the controllers.

transfer(): lossy chain-matrix transfer function with yielding walls, radiation
load, and a nasal side branch; used for synthesis and to check formants().
"""
import jax, jax.numpy as jnp, numpy as np
RHO, C = 1.14e-3, 35000.0
FW = 190.0          # closed-tract (wall) resonance, Hz
AMIN = 1e-3

def formants_from_area(A, L, n=3):
    A = jnp.maximum(A, AMIN)
    end = 0.8 * jnp.sqrt(A[-1] / jnp.pi)
    # pressure nodes at section centres, inertances between them
    cap = A * L / (RHO * C ** 2)
    half = RHO * L / (2 * A)
    ind = jnp.concatenate([half[:-1] + half[1:], jnp.array([half[-1] + RHO * end / A[-1]])])
    # K = D diag(1/ind) D^T, scaled by cap^-1/2
    g = 1 / ind
    diag = jnp.concatenate([g[:1], g[:-1] + g[1:]])
    s = 1 / jnp.sqrt(cap)
    M = jnp.diag(diag * s * s) - jnp.diag(g[:-1] * s[:-1] * s[1:], 1) - jnp.diag(g[:-1] * s[:-1] * s[1:], -1)
    lam = jnp.linalg.eigvalsh(M)[:n]
    f = jnp.sqrt(jnp.maximum(lam, 1.0)) / (2 * jnp.pi)
    return jnp.sqrt(f ** 2 + FW ** 2)

# ---- lossy chain matrix -----------------------------------------------------
NAS_A = np.array([1.5, 3.0, 4.5, 3.5, 2.5, 2.0, 1.8, 1.5, 1.2, 1.0, 0.8])   # generic nasal tract
NAS_L = np.full(11, 1.0)
WM, WB, WK = 1.5, 1600., 3.0e5      # wall mass, resistance, stiffness per unit area

def _section(w, A, l):
    S = 2 * np.sqrt(np.pi * A)
    mu, eta, lam_, cp = 1.86e-4, 1.4, 5.5e-5, 0.24
    R = S * l / A ** 2 * np.sqrt(w * RHO * mu / 2)
    G = S * l * (eta - 1) / (RHO * C ** 2) * np.sqrt(lam_ * w / (2 * cp * RHO))
    Z = R + 1j * w * RHO * l / A
    Y = G + 1j * w * A * l / (RHO * C ** 2) + S * l / (WB + 1j * w * WM + WK / (1j * w))
    g = np.sqrt(Z * Y); zc = np.sqrt(Z / Y)
    return np.cosh(g), zc * np.sinh(g), np.sinh(g) / zc, np.cosh(g)

def _zrad(w, A):
    a = np.sqrt(A / np.pi); k = w / C
    return RHO * C / A * ((k * a) ** 2 / 4 + 1j * 8 * k * a / (3 * np.pi))

def _chain(w, A, L):
    M = [np.ones_like(w, complex), np.zeros_like(w, complex), np.zeros_like(w, complex), np.ones_like(w, complex)]
    for a, l in zip(A, L):
        q = _section(w, a, l)
        M = [M[0] * q[0] + M[1] * q[2], M[0] * q[1] + M[1] * q[3],
             M[2] * q[0] + M[3] * q[2], M[2] * q[1] + M[3] * q[3]]
    return M

def transfer(f, A, L, velum=0.0, src=0, n_vel=23):
    """Volume-velocity transfer from a source at section `src` (0 = glottis,
    flow source; >0 = series pressure source at that junction) to the
    radiated flow (lips + nostrils)."""
    w = 2 * np.pi * np.maximum(np.asarray(f, float), 20.0)
    A = np.maximum(np.asarray(A, float), AMIN); L = np.asarray(L, float)
    Zr = _zrad(w, A[-1])
    if velum > 0.02:
        An = NAS_A.copy(); An[0] = velum; Mn = _chain(w, An, NAS_L)
        Zrn = _zrad(w, An[-1])
        Zn = (Mn[0] * Zrn + Mn[1]) / (Mn[2] * Zrn + Mn[3])
        tn = 1 / (Mn[2] * Zrn + Mn[3])
    else:
        Zn = None
    def down(i):           # impedance looking to the lips from junction i, and U_out/U_in
        if Zn is None or i >= n_vel:
            M = _chain(w, A[i:], L[i:]); d = M[2] * Zr + M[3]
            return (M[0] * Zr + M[1]) / d, 1 / d
        Mf = _chain(w, A[n_vel:], L[n_vel:]); d = Mf[2] * Zr + Mf[3]
        Zf = (Mf[0] * Zr + Mf[1]) / d
        Zp = Zf * Zn / (Zf + Zn); tout = (Zn / (Zf + Zn)) / d + (Zf / (Zf + Zn)) * tn
        Mb = _chain(w, A[i:n_vel], L[i:n_vel]); d2 = Mb[2] * Zp + Mb[3]
        return (Mb[0] * Zp + Mb[1]) / d2, tout / d2
    if src == 0:
        return down(0)[1]
    Zf, t = down(src)
    # impedance looking back to a nearly closed glottis
    M = _chain(w, A[:src][::-1], L[:src][::-1])
    Zg = 1e3 + 1j * w * 0.02
    Zb = (M[0] * Zg + M[1]) / (M[2] * Zg + M[3])
    return t / (Zf + Zb)

def peaks(f, H, n=3):
    m = 20 * np.log10(np.abs(H)); i = np.where((m[1:-1] > m[:-2]) & (m[1:-1] >= m[2:]))[0] + 1
    out = []
    for k in i[:n]:
        a, b, c = m[k - 1:k + 2]; out.append(f[k] + 0.5 * (a - c) / (a - 2 * b + c) * (f[1] - f[0]))
    return np.array(out)
