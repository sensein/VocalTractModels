"""Breathing: lung volume, elastic recoil, and respiratory muscle pressure (cm H2O, liters, seconds).

Alveolar pressure is recoil plus net muscle pressure, both from two activation signals through first-order muscles. Subglottal
pressure is alveolar pressure less the loss in the lower airway. Controlling speech pressure means cancelling a recoil that
changes sign as volume falls: inspiratory muscles hold back at high volume, expiratory muscles push below it."""
import numpy as np
class Lungs(dict):
    """Adult male values: vital capacity, functional residual capacity as a share of it, compliance of lungs and chest wall."""
    def __init__(s, **k): super().__init__(VC=5.0, frc=.38, C=.10, Raw=1.5, tau=.06, Pexp=100., Pinsp=80.); s.update(k); s.__dict__ = s
def recoil(V, an):
    """Relaxation pressure at volume V (liters above residual volume): linear near FRC, stiffer near the limits."""
    x = V / an.VC; f = an.frc; return an.VC * (x - f) / an.C * (1 + 2.0 * (x - f) ** 2)
def simulate(ae, ai, Ug, dt, V0, an=Lungs()):
    """Activations (0 to 1) of expiratory and inspiratory muscles, flow out in cm^3/s -> subglottal pressure and volume."""
    n = len(ae); V = np.zeros(n); Ps = np.zeros(n); Pm = np.zeros(n); v = V0; e, i = ae[0], ai[0]; k = 1 - np.exp(-dt / an.tau)
    for t in range(n): e += k * (ae[t] - e); i += k * (ai[t] - i); Pm[t] = an.Pexp * e - an.Pinsp * i; Ps[t] = recoil(v, an) + Pm[t] - an.Raw * Ug[t] / 1000; V[t] = v; v -= Ug[t] / 1000 * dt
    return Ps, V, Pm
def feedforward(target, Ug, dt, V0, an=Lungs()):
    """Activations that give a target pressure when recoil and flow are predicted (an inverse model with muscle lead)."""
    V = V0 - np.r_[0, np.cumsum(Ug[:-1])] / 1000 * dt; need = target - recoil(V, an) + an.Raw * Ug / 1000; need = need + an.tau * np.gradient(need, dt); return np.maximum(need, 0) / an.Pexp, np.maximum(-need, 0) / an.Pinsp
