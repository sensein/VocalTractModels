"""Laryngeal muscle activation from firing motor units, as a source of variation in the voice.

Each muscle has 10 groups of motor units, recruited in order as the drive grows; each unit fires at irregular intervals and each spike adds
a twitch. The scheme and constants follow Manriquez et al. (2019, doi 10.1109/TNSRE.2019.2906030): units per group, twitch times of
35 ms (slow) and 15 ms (fast), 5 Hz of drive between recruitments, 150 Hz ceiling, irregularity falling from 0.2 to 0.1. Their equations were
not readable in the copy used, so the twitch shape and the normalization (mean activation proportional to drive, full at 200 Hz) are ours."""
import numpy as np; from scipy.signal import fftconvolve
MUSCLE = dict(CT=(44, .47), TA=(35, .35), LCA=(35, .35))          # units per group, share of slow units; LCA set equal to TA
def twitch(tau, sr): t = np.arange(int(8 * tau * sr)) / sr; return t / tau * np.exp(1 - t / tau)
def fluctuation(a, sr=1000, muscle='CT', rng=None, cv=None, groups=10):
    """Activation divided by its expected value, for a mean activation a (array over time at rate sr)."""
    rng = rng or np.random.default_rng(0); a = np.atleast_1d(np.asarray(a, float)); M, slow = MUSCLE[muscle]; pre = int(.3 * sr); a = np.r_[np.full(pre, a[0]), a]; n = len(a); F = 200 * np.clip(a, .02, 1.); S = np.zeros(n); E = np.zeros(n)
    for j in range(groups):
        tau = .035 if j < round(slow * groups) else .015; k = twitch(tau, sr); r = np.clip(F - 5 * j, 0, 150); c = cv if cv is not None else np.interp(r.mean(), [10, 150], [.2, .1]); ph = np.r_[0, np.cumsum(r) / sr]; tot = ph[-1]; imp = np.zeros(n)
        for u in range(M):                                          # spikes at irregular steps of the accumulated drive
            s = rng.uniform() + np.cumsum(np.maximum(rng.normal(1, c, int(tot * 1.3) + 5), .05)); s = s[s < tot]; imp += np.bincount(np.minimum(np.searchsorted(ph, s) - 1, n - 1), minlength=n)
        S += fftconvolve(imp, k)[:n]; E += fftconvolve(r * M / sr, k)[:n]
    return (S / np.maximum(E, 1e-9))[pre:]
