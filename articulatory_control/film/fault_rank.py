"""Which stretch of the model's sentences costs the most: the envelope of the film's spectrum replaces the model's in one stretch at a time (each vowel's middle, and the 35 ms next to each consonant), and the
intelligibility measure of the whole sentence is taken again. The model keeps its own source. fault_rank.py VERSION (a key of versions_new.pkl)"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); MODE = sys.argv[1:]; sys.argv = sys.argv[:1] + ['none']
from film.sound_check import *; from scipy.linalg import solve_toeplitz
SON = VOWELS | {'l', 'w', 'j', 'n', 'v'}; NF = 1024
def lpe(s, T, order=16, win=.026):
    n = int(win * FS); w = np.hanning(n); pre = np.r_[s[0], s[1:] - .9 * s[:-1]]; E = np.zeros((T, NF // 2 + 1))
    for t in range(T): c = t * 80; a0 = max(c - n // 2, 0); x = pre[a0:a0 + n]; x = np.pad(x, (0, n - len(x))) * w; a = np.correlate(x, x, 'full')[n - 1:n + order]; a[0] = a[0] * 1.0003 + 1e-9; h = solve_toeplitz(a[:-1], a[1:]); E[t] = 10 * np.log10(max(a[0] - h @ a[1:], 1e-12)) - 20 * np.log10(abs(np.fft.rfft(np.r_[1, -h], NF)))
    return E
def frames(s, G):
    """Each 10 ms frame of s with the gain G (dB) of its step."""
    W = signal.windows.hann(160, sym=False); T = len(G); out = np.zeros((T, NF))
    for t in range(1, T - 1): x = s[t * 80 - 80:t * 80 + 80]; out[t] = np.fft.irfft(np.fft.rfft(np.pad(x, (0, 160 - len(x))) * W, NF) * 10 ** (G[t] / 20), NF)
    return out
def join(F, n):
    out = np.zeros(n + 2 * NF); [out.__setitem__(slice(t * 80 - 80, t * 80 - 80 + NF), out[t * 80 - 80:t * 80 - 80 + NF] + F[t]) for t in range(1, len(F) - 1)]; return out[:n]
def stretches(i):
    q = Q_[i]; S = SEG[i]; o = []
    for k, (p, a, b) in enumerate(S):
        if p not in SON: continue
        l = S[k - 1][0] if k else '#'; r = S[k + 1][0] if k + 1 < len(S) else '#'; e = min(.035, .4 * (b - a)); lo = e if l not in SON else 0.; hi = e if r not in SON else 0.
        o += [(f'{p} middle ({l}_{r})', a + lo, b - hi)] + ([(f'{l} into {p}', a, a + lo)] if lo else []) + ([(f'{p} into {r}', b - hi, b)] if hi else [])
    return [(n, a - q['t0'], b - q['t0']) for n, a, b in o]
def rank(i, s):
    r = sent(i); n = min(len(r), len(s)); r, s = r[:n], s[:n]; T = n // 80; s = s * np.sqrt((r ** 2).mean() / (s ** 2).mean()); D = lpe(r, T) - lpe(s, T); k = int(5000 / FS * NF); D[:, k:] = D[:, k:k + 1]; D = np.clip(D, -30, 30); F0, F1 = frames(s, 0 * D), frames(s, D); base = estoi(r, join(F0, n)); t = np.arange(T) * .005; W = {}; allw = np.zeros(T)
    out = []
    for nm, a, b in stretches(i): w = ((t >= a) & (t < b)).astype(float); allw = np.maximum(allw, w); out.append((nm, round(1000 * (estoi(r, join(F0 + w[:, None] * (F1 - F0), n)) - base), 1), round(float(b - a) * 1000)))
    parts = {}
    for key in ('middle', 'into'): w = np.zeros(T); [w.__setitem__((t >= a) & (t < b), 1) for nm, a, b in stretches(i) if key in nm]; parts[key] = round(estoi(r, join(F0 + w[:, None] * (F1 - F0), n)), 3)
    return base, round(estoi(r, join(F0 + allw[:, None] * (F1 - F0), n)), 3), round(estoi(r, join(F1, n)), 3), parts, sorted(out, key=lambda x: -x[1])
if __name__ == '__main__':
    V = pickle.load(open(f'{DATA}/versions_new.pkl', 'rb'))[MODE[0]]
    for i in (0, 1): b, a, e, p, o = rank(i, V[i]); print(f'sentence {i + 1}: as it is {b:.3f}, all voiced stretches {a}, everything {e}, by part {p}'); print('  ' + '; '.join(f'{n} +{g} ({d} ms)' for n, g, d in o[:16]))
