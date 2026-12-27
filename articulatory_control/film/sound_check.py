"""How close a synthetic sentence is to the film's, sound by sound. Mean spectral distance hid closures that leaked, bursts that were missing, and an /l/ that turned to noise.

estoi: extended short-time objective intelligibility (Jensen & Taal, 2016), written from its definition: agreement of the band envelopes over 384 ms, 0 to 1, with the film's sound as the reference.
phones: each segment of the model is compared with every segment of the film's two sentences (mel cepstra with their changes, aligned in time); counted is how often the closest one is the same phone, with
the same place in the sentence allowed. levels: level of each segment below and above 3.5 kHz, in dB below the version's own peak, beside the film's."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); ARG = sys.argv[1:]; sys.argv = sys.argv[:1] + ['none']
from film.compare_sound import *; from film.sentences import SEG; from film.voice_fit import sentences
SR_ = 10000; VOWELS = set('aɪ ɛ ə ɑ i ɔ ɪ æ ʊ ʌ ɚ u oʊ'.split())
def bands3(sr=SR_, n=512):
    f = np.fft.rfftfreq(n, 1 / sr); cf = 150 * 2 ** (np.arange(15) / 3); return np.stack([((f >= c * 2 ** (-1 / 6)) & (f < c * 2 ** (1 / 6))).astype(float) for c in cf])
def env3(x): f, t, S = signal.stft(signal.resample_poly(x, SR_, FS), SR_, window='hann', nperseg=256, noverlap=128, nfft=512, boundary=None); return np.sqrt(bands3() @ abs(S) ** 2)
def estoi(ref_, s, N=30):
    X, Y_ = env3(ref_), env3(s); n = min(X.shape[1], Y_.shape[1]); e = 20 * np.log10(np.sqrt((X[:, :n] ** 2).sum(0)) + 1e-9); k = e > e.max() - 40; X, Y_ = X[:, :n][:, k], Y_[:, :n][:, k]; r = []
    nz = lambda M: (lambda q: q / (np.linalg.norm(q, axis=0, keepdims=True) + 1e-9))((lambda q: q - q.mean(0, keepdims=True))((lambda q: q / (np.linalg.norm(q, axis=1, keepdims=True) + 1e-9))(M - M.mean(1, keepdims=True))))
    for m in range(N, X.shape[1] + 1): r.append((nz(X[:, m - N:m]) * nz(Y_[:, m - N:m])).sum() / N)
    return float(np.mean(r))
def cep(s, floor=None):
    M = mel(s); M = M - np.percentile(M, 99); F = mel(ref(45.6, FS)).mean(1) if floor is None else floor; M = np.maximum(M, floor[:, None]) if floor is not None else M; from scipy.fft import dct; c = dct(M, axis=0, norm='ortho')[:13] / 10; c[0] *= .5; return np.r_[c, 3 * np.gradient(c, axis=1)]
def floor_(si): r = sent(si); M = mel(r); return NOISE + 2 - np.percentile(M, 99)
def sent(si): q = Q_[si]; return ref(q['t0'], int(len(q['x']) * .005 * FS))
Q_ = sentences()
def seg_(c, si, a, b): t0 = Q_[si]['t0']; i, j = (max(int(round((v - t0) / .005)) - 2, 0) for v in (a, b)); return c[:, i:max(j, i + 3)]
def dtw(a, b):
    D = np.sqrt(((a[:, :, None] - b[:, None]) ** 2).sum(0)); n, m = D.shape; G = np.full((n + 1, m + 1), np.inf); G[0, 0] = 0
    for i in range(n):
        for j in range(m): G[i + 1, j + 1] = D[i, j] + min(G[i, j], G[i, j + 1] + .5, G[i + 1, j] + .5)
    return G[n, m] / max(n, m) + .3 * abs(np.log(n / m))
def base(p): return dict(oʊ='oʊ').get(p, p)
def phones(S, own=False):
    """S: two sentences. Share of segments whose nearest film segment is the same phone. own: the film against itself, the same segment left out (phones with one token dropped)."""
    F = [cep(sent(i), floor_(i)) for i in (0, 1)]; T = [(p, i, seg_(F[i], i, a, b)) for i in (0, 1) for p, a, b in SEG[i]]; C_ = [cep(s, floor_(i)) for i, s in enumerate(S)]; hit = []
    for i in (0, 1):
        for n, (p, a, b) in enumerate(SEG[i]):
            x = seg_(C_[i], i, a, b); k = n + (len(SEG[0]) if i else 0); d = [dtw(x, y) if not (own and k == m) else np.inf for m, (_, _, y) in enumerate(T)]
            if own and sum(t[0] == p for t in T) < 2: continue
            hit.append((i, p, T[int(np.argmin(d))][0], sorted(range(len(d)), key=lambda m: d[m]).index(k) if not own else -1))
    return hit
def levels(s, si):
    q = Q_[si]; lo = signal.sosfiltfilt(signal.butter(4, [80, 3500], 'band', fs=FS, output='sos'), s); hi = signal.sosfiltfilt(signal.butter(4, [3500, 5300], 'band', fs=FS, output='sos'), s); e = lambda x: 10 * np.log10(np.convolve(x ** 2, np.hanning(160) / 80, 'same') + 1e-14); L, H = e(lo), e(hi); pk = np.percentile(L, 99.5); out = []
    for p, a, b in SEG[si]:
        i, j = int((a - q['t0']) * FS), int((b - q['t0']) * FS); w = slice(i + (j - i) // 4, j - (j - i) // 4) if not p.endswith('+') else slice(i, j); f = np.median if not p.endswith('+') else np.max; out.append((p, f(L[w]) - pk, f(H[w]) - pk))
    return out
def score(S):
    h = phones(S); v = [x for x in h if x[1] in VOWELS]; c = [x for x in h if x[1] not in VOWELS]; hit = lambda L: 100 * np.mean([x[1] == x[2] for x in L]); lv = [(np.array([y[1:] for y in levels(S[i], i)]) - np.array([y[1:] for y in levels(sent(i), i)])) for i in (0, 1)]; lv = np.concatenate(lv)
    return dict(estoi=[round(estoi(sent(i), S[i][:len(sent(i))]), 3) for i in (0, 1)], phones=round(hit(h)), vowels=round(hit(v)), consonants=round(hit(c)), level_low=round(float(np.mean(np.maximum(abs(np.clip(lv[:, 0], -20, 40)), 0))), 1), level_high=round(float(np.mean(abs(np.clip(lv[:, 1], -20, 40)))), 1), dist=[round(float(dist(S[i], sent(i))[0]), 2) for i in (0, 1)])
def lpc_vocoder(si, order=13, plain=True, seed=0):
    """The film's sound through a filter fitted to it every 5 ms, driven by pulses at its pitch or by noise: what a source and a filter can do at best."""
    q = Q_[si]; r = signal.resample_poly(sent(si), 11025, FS); sr = 11025; pre = np.r_[r[0], r[1:] - .95 * r[:-1]]; hop = int(sr * .005); n = len(r); T = n // hop; f0 = f0s(q, T); voi = np.r_[q['voi'], np.zeros(max(0, T - len(q['voi'])))][:T] > 0; w = np.hanning(int(.022 * sr)); rng = np.random.default_rng(seed); ph = np.cumsum(np.interp(np.arange(n) / sr, np.arange(T) * .005, f0)) / sr; pul = np.diff(np.floor(ph), prepend=0) * np.sqrt(sr / np.interp(np.arange(n) / sr, np.arange(T) * .005, f0)); no = rng.normal(size=n); out = np.zeros(n); W = signal.windows.hann(2 * hop, sym=False); g_ = np.interp(np.arange(n) / sr, np.arange(T) * .005, voi.astype(float)); src = pul * (g_ > .5) + no * np.where(g_ > .5, .08, 1.)
    from scipy.linalg import solve_toeplitz
    for t in range(1, T - 1):
        c = t * hop; x = pre[max(c - len(w) // 2, 0):][:len(w)]; x = x * w[:len(x)]; ac = np.correlate(x, x, 'full')[len(x) - 1:len(x) + order]; ac[0] *= 1.0005; ac[0] += 1e-12; a = solve_toeplitz(ac[:-1], ac[1:]); e = np.sqrt(max(ac[0] - a @ ac[1:], 1e-14) / (w ** 2).sum()); A = np.r_[1, -a]; f = np.fft.rfft(A, 512); o = np.fft.irfft(np.fft.rfft(src[c - hop:c + hop] * W, 512) / f) * e; m = min(512, n - c + hop); out[c - hop:c - hop + m] += o[:m]
    return signal.resample_poly(signal.lfilter([1], [1, -.95], out), FS, sr)
def splice(si, s, own):
    """The film's sound with the model's put in for some segments (own: test on the phone), at the same local level, 5 ms crossfades."""
    q = Q_[si]; r = sent(si).copy(); n = min(len(r), len(s)); r = r[:n]; s = s[:n]; g = 10 ** (dist(s, r)[1] / 20); w = np.zeros(n)
    for p, a, b in SEG[si]:
        if own(p): w[int((a - q['t0']) * FS):int((b - q['t0']) * FS)] = 1
    w = np.convolve(w, np.hanning(80) / np.hanning(80).sum(), 'same'); return r * (1 - w) + s * g * w
if __name__ == '__main__':
    load_ = lambda nm: [pickle.load(open(f'{DATA}/tongue_sound/{i}_{nm}.pkl', 'rb'))['s'] for i in (0, 1)]; V = {'film, filtered pulses and noise (ceiling)': [lpc_vocoder(i) for i in (0, 1)], 'rigid tongue': [render_folds(q, PF) for q in Q_], 'new tongue, fitted to the film': load_('commands fit'), 'new tongue, regions': load_('regions')}
    h = phones([sent(0), sent(1)], own=True); print('film against its other tokens: same phone', round(100 * np.mean([x[1] == x[2] for x in h])), '% of', len(h))
    for k, S in V.items(): print(k, score(S), flush=True)
    vow = lambda p: p in VOWELS | {'l', 'w', 'j'}
    for k in ('rigid tongue', 'new tongue, regions'): print('film with vowels from:', k, score([splice(i, V[k][i], vow) for i in (0, 1)])); print('film with consonants from:', k, score([splice(i, V[k][i], lambda p: not vow(p)) for i in (0, 1)]), flush=True)
    pickle.dump(V, open(f'{DATA}/versions_old.pkl', 'wb'))
