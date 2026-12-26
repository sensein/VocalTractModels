"""Formants from the amplitudes of the harmonics, by discrete all-pole modeling
(El-Jaroudi and Makhoul, 1991). Ordinary linear prediction pulls F1 toward the
nearest harmonic, so the same change of F1 looks larger or smaller depending on
where it falls between harmonics. That distorts compensation, above all with one
direction of shift. Here the all-pole envelope is fitted at the harmonics only."""
# Copied from browser-perturbation/analysis (pull request 7), so that this folder runs alone.
import numpy as np
from scipy.signal import resample_poly

def formants(x, fs, times, f0, order=19, rate=16000, periods=4., top=None, iterations=40):
    """x: sound; times: s; f0: Hz at each time (nan where unvoiced). Returns an
    array (time, 4) of the four lowest resonances under 400 Hz of bandwidth."""
    if fs != rate: g = np.gcd(int(fs), int(rate)); x = resample_poly(x, rate // g, fs // g)
    x = np.append(x[0], x[1:] - .97 * x[:-1]); out = np.full((len(times), 4), np.nan); idx = np.where(np.isfinite(f0) & (f0 > 40))[0]
    if not len(idx): return out
    top = top or rate / 2 * .95; H = int(top / np.nanmin(f0[idx])); P = np.zeros((len(idx), H)); W = np.zeros((len(idx), H))
    for k, i in enumerate(idx):
        n = int(round(periods * rate / f0[i])); c = int(round(times[i] * rate)); a = c - n // 2
        if a < 0 or a + n > len(x): W[k] = 0; continue
        w = np.hanning(n + 2)[1:-1]; s = x[a:a + n] * w; h = np.arange(1, int(top / f0[i]) + 1); ph = np.exp(-2j * np.pi * np.outer(h * f0[i] / rate, np.arange(n) - (n - 1) / 2)); P[k, :len(h)] = np.abs(ph @ s) ** 2 / w.sum() ** 2; W[k, :len(h)] = 1
    ok = W.sum(1) > order * .5; idx, P, W = idx[ok], P[ok], W[ok]
    if not len(idx): return out
    w = 2 * np.pi * np.arange(1, H + 1)[None] * f0[idx][:, None] / rate; N = W.sum(1, keepdims=True); lags = np.arange(order + 1); C = np.cos(w[..., None] * lags); E = np.exp(-1j * w[..., None] * lags)
    P = P / (P * W).sum(1, keepdims=True) * N; R = np.einsum('fh,fhk->fk', P * W, C) / N; T = R[:, np.abs(lags[:, None] - lags[None])] + np.eye(order + 1) * 1e-7 * R[:, :1, None]; Ti = np.linalg.inv(T)
    a = Ti[:, :, 0].copy(); a = a / np.sqrt(np.maximum(a[:, :1], 1e-12)); 
    for _ in range(iterations):
        A = np.einsum('fhk,fk->fh', E, a); hh = np.einsum('fh,fhk->fk', W / np.where(np.abs(A) < 1e-9, 1e-9, A), E).real / N       # impulse response of 1/A at negative times, sampled at the harmonics
        a = .5 * a + .5 * np.einsum('fij,fj->fi', Ti, hh)
    a = a / a[:, :1]; M = np.zeros((len(a), order, order)); M[:, 0] = -a[:, 1:]; M[:, np.arange(1, order), np.arange(order - 1)] = 1; z = np.linalg.eigvals(M); f = np.angle(z) * rate / 2 / np.pi; b = -np.log(np.maximum(np.abs(z), 1e-9)) * rate / np.pi
    f = np.where((f > 90) & (np.abs(b) < 400), f, np.inf); f = np.sort(f, 1)[:, :4]; out[idx] = np.where(np.isfinite(f), f, np.nan); return out
def pick(F, ref1, ref2):
    """F1 and F2: the resonances nearest to the reference tracks."""
    d = lambda r: np.where(np.isfinite(F), np.abs(F - r[:, None]), np.inf); g = lambda r: np.take_along_axis(F, d(r).argmin(1)[:, None], 1)[:, 0]
    return g(ref1), g(ref2)
