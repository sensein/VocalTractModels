"""Vocal folds: three-mass body-cover model (Story & Titze, 1995) set by muscle activations (Titze & Story, 2002).

Activations a_CT, a_TA, a_LCA in [0, 1] set strain, length, thickness, depths, fiber stresses, and from them masses and
stiffnesses. The folds are driven by the pressure below and above the glottis, so F0, open quotient, and level come out of the
simulation. Tissue constants are those listed by Alzamendi et al. (2022, their Table IV); the geometry and stiffness rules are
Titze and Story's as recalled here, not checked against that paper. cgs units; pressure in dyn/cm^2 (980 = 1 cm H2O)."""
import numpy as np, numba as nb
RHO_T, RHO_A, C_A = 1.04, 1.14e-3, 35000.
class Larynx(dict):
    """Speaker constants: resting length and thickness (cm), layer depths, tissue stress scale, shear moduli."""
    def __init__(s, **k): super().__init__(L0=1.6, T0=.30, Dmus=.40, Dlig=.20, Dmuc=.20, kt=1.0, muc=5000., mub=10000., gap=.0); s.update(k); s.__dict__ = s
MALE = Larynx()
def passive(e, s0, s2, B, e1, e2): return np.where(e < e1, 0., -s0 / e1 * (e - e1) + np.where(e > e2, s2 * (np.exp(np.minimum(B * (e - e2), 30)) - 1 - B * (e - e2)), 0.))
def posture(ct, ta, lc, an=MALE):
    """Mechanical parameters for a set of activations. Returns the parameter vector used by `run`."""
    ct, ta, lc = (np.asarray(v, float) for v in (ct, ta, lc)); e = .2 * (3. * ct - ta) - .2 * lc; L = an.L0 * (1 + e); T = an.T0 / (1 + .8 * e); zn = (1 + ta) * T / 3
    Db = (ta * an.Dmus + .5 * an.Dlig) / (1 + .2 * e); Dc = (an.Dmuc + .5 * an.Dlig) / (1 + .2 * e); k = an.kt
    muc = passive(e, 1.0e4 * k, 2.0e5 * k, 4.4, -.5, -.3); lig = passive(e, 2.0e4 * k, 1.4e4 * k, 13., -.5, -.3); mus = passive(e, 2.0e4 * k, 1.5e4 * k, 6.5, -.5, -.05) + ta * 1.5e6 * k * np.maximum(0, 1 - 1.07 * (e - .2) ** 2)
    sb = (.5 * lig * an.Dlig + mus * ta * an.Dmus) / Db; sc = (muc * an.Dmuc + .5 * lig * an.Dlig) / Dc; r = zn / T
    m1 = RHO_T * L * T * Dc * r; m2 = RHO_T * L * T * Dc * (1 - r); mb = RHO_T * L * T * Db
    k1 = 2 * an.muc * L * T / Dc * r + np.pi ** 2 * sc * Dc / L * T * r; k2 = 2 * an.muc * L * T / Dc * (1 - r) + np.pi ** 2 * sc * Dc / L * T * (1 - r); kb = 2 * an.mub * L * T / Db + np.pi ** 2 * sb * Db / L * T
    kc = np.maximum((.5 * an.muc * L * Dc / T / np.maximum(1 / 3 - r * (1 - r), .02) - 2 * an.muc * L * T / Dc) * r * (1 - r), 0.)
    x2 = .25 * an.L0 * (1 - 2. * lc); x1 = x2 + T * (.05 - .15 * e)
    return np.stack(np.broadcast_arrays(L, T, zn, m1, m2, mb, k1, k2, kb, kc, x1, x2), -1), e
@nb.njit(cache=True, fastmath=True)
def run(P, Ps, Pe, sr, abd, y0, Rs=8., It=.010, Rt=3., z2=.6):
    """P: n x 12 mechanical parameters, Ps lung pressure, Pe pressure above the glottis (dyn/cm^2), abd extra half-width (cm).
    It, Rt: inertance and resistance of the air column above the glottis (skews the flow pulse and lowers the phonation threshold).
    Returns glottal flow, area, lower and upper half-widths. y0: 8 initial states (3 displacements, 3 velocities, flow, pressure of the air column)."""
    n = len(Ps); h = 1. / sr; ug = np.zeros(n); ag = np.zeros(n); X1 = np.zeros(n); X2 = np.zeros(n); u1, u2, ub, v1, v2, vb = y0[:6]; U = y0[6]; pa = y0[7]
    for i in range(n):
        L, T, zn, m1, m2, mb, k1, k2, kb, kc, x01, x02 = P[i]; x01 = max(x01, 0.) + abd[i]; x02 = max(x02, 0.) + abd[i]
        x1, x2 = x01 + u1, x02 + u2; a1, a2 = 2 * L * max(x1, 0.), 2 * L * max(x2, 0.); am = min(a1, a2); p = Ps[i] - Rs * U; pe = Pe[i] + pa
        if a1 <= 0: P1, P2 = Ps[i], (pe if a2 > 0 else 0.)
        elif a2 <= 0: P1, P2 = Ps[i], Ps[i]
        else: P1 = p - (p - pe) * (am / a1) ** 2; P2 = pe if a2 >= a1 else p - (p - pe) * (am / a2) ** 2
        F1, F2 = P1 * L * zn, P2 * L * (T - zn)
        d1, d2, db = 2 * .1 * np.sqrt(m1 * k1), 2 * z2 * np.sqrt(m2 * k2), 2 * .1 * np.sqrt(mb * kb); c1, c2 = 100., 100.
        r1, r2 = u1 - ub, u2 - ub; s1 = -k1 * (r1 + c1 * r1 ** 3) - d1 * (v1 - vb); s2 = -k2 * (r2 + c2 * r2 ** 3) - d2 * (v2 - vb); q = kc * (u1 - u2)
        if x1 < 0: s1 -= 3 * k1 * (x1 + 500. * x1 ** 3) + 2 * .4 * np.sqrt(m1 * k1) * v1
        if x2 < 0: s2 -= 3 * k2 * (x2 + 500. * x2 ** 3) + 2 * .4 * np.sqrt(m2 * k2) * v2
        v1 += h * (s1 - q + F1) / m1; v2 += h * (s2 + q + F2) / m2; vb += h * (-kb * (ub + 100. * ub ** 3) - db * vb - (-k1 * (r1 + c1 * r1 ** 3) - d1 * (v1 - vb)) - (-k2 * (r2 + c2 * r2 ** 3) - d2 * (v2 - vb))) / mb
        u1 += h * v1; u2 += h * v2; ub += h * vb
        am = max(am, 1e-4); g = 1.1 * RHO_A / 2 / am ** 2; R = Rs + Rt + It / h + 12 * 1.86e-4 * L * L * T / am ** 3; dp = Ps[i] - Pe[i] + It / h * U; U1 = np.sign(dp) * (-R + np.sqrt(R * R + 4 * g * abs(dp))) / 2 / g; pa = It * (U1 - U) / h + Rt * U1; U = U1
        ug[i] = U; ag[i] = am; X1[i] = x1; X2[i] = x2
    y0[:] = np.array([u1, u2, ub, v1, v2, vb, U, pa]); return ug, ag, X1, X2
SR = 44100
def steady(ct, ta, lc, ps, an=MALE, dur=.35, pe=0., abd=0.):
    """Sustained phonation at constant activation: F0, mean flow, peak negative flow derivative, open quotient."""
    n = int(dur * SR); p, e = posture(ct, ta, lc, an); ug, ag, _, _ = run(np.tile(p, (n, 1)), np.full(n, ps * 980.), np.full(n, pe * 980.), SR, np.full(n, float(abd)), np.array([.01, .01, 0., 0., 0., 0., 0., 0.]))
    y = ug[-n // 2:]; a = y - y.mean(); amp = a.max() - a.min()
    if amp < 20: return dict(f0=0., ug=y.mean(), mfdr=0., oq=1., e=float(e), amp=amp)
    F = np.fft.rfft(a * np.hanning(len(a)), 4 * len(a)); ac = np.fft.irfft(abs(np.fft.rfft(a, 2 * len(a))) ** 2)[:len(a)]; ac /= ac[0] * np.linspace(1, .001, len(a)); lo, hi = SR // 500, SR // 50; k = lo + np.argmax(ac[lo:hi]); pk = [j for j in range(lo + 1, hi) if ac[j] > ac[j - 1] and ac[j] >= ac[j + 1] and ac[j] > .9 * ac[k]]; k = pk[0] if pk else k
    d = np.convolve(np.diff(y), np.ones(3) / 3, 'same') * SR; ar = ag[-n // 2:]; return dict(f0=SR / k, ug=y.mean(), mfdr=-d.min(), oq=float((ar > .02 * ar.max()).mean()), e=float(e), amp=amp)
if __name__ == '__main__':
    for ps in (4, 6, 8, 10):
        for ct in (0., .1, .2, .3, .4, .5): r = steady(ct, .2, .5, ps); print(ps, ct, {k: round(float(v), 3) for k, v in r.items()})
