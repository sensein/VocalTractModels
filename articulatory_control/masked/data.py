"""One clock of 10 ms for three streams: plan (sounds with their neighbors, stress, place), movement (SPARC's twelve channels, pitch, loudness), and hearing (cochleagram at 1 ms, ten steps to a patch)."""
import numpy as np
from scipy import signal
VOWELS = set('i ɪ ɛ æ ɑ ʌ ʊ u aɪ oʊ ə ɚ eɪ aʊ ɔɪ'.split()); SOUNDS = ['#'] + sorted(VOWELS | set('p t k b d g s z ʃ ʒ f v θ ð n m ŋ l w j h ɹ tʃ dʒ'.split())); IX = {p: i for i, p in enumerate(SOUNDS)}; NF = 5 * len(SOUNDS) + 24; NP = NF + 4; FS = 16000
def features(words):
    """One row for each sound. words: [(sounds, place of the stressed sound or None, content word)]."""
    s = []
    for wi, (ph, st, c) in enumerate(words):
        nv = [k for k, p in enumerate(ph) if p in VOWELS]
        for k, p in enumerate(ph): s.append((p, [k == st, bool(c), k == 0, k == len(ph) - 1, wi == len(words) - 1, bool(nv) and k > nv[-1], wi == 0, len(ph) <= 2]))
    n = len(s); X = np.zeros((n, NF), 'float32'); N = len(SOUNDS)
    for i in range(n):
        for a, j in enumerate(range(i - 2, i + 3)): X[i, a * N + (IX.get(s[j][0], 0) if 0 <= j < n else 0)] = 1
        for a, j in enumerate(range(i - 1, i + 2)): X[i, 5 * N + a * 8:5 * N + a * 8 + 8] = s[j][1] if 0 <= j < n else 0
    return X
def plan(words, ed, n):
    """Each 10 ms: features of the sound, how far it has come, and its length."""
    x = features(words); X = np.zeros((n, NP), 'float32'); t = (np.arange(n) + .5) * .01; i = np.searchsorted(ed, t) - 1; ok = (i >= 0) & (i < len(x)); X[ok, :NF] = x[i[ok]]; a, b = ed[i[ok]], ed[i[ok] + 1]; X[ok, -4] = (t[ok] - a) / (b - a); X[ok, -3] = np.log(np.maximum(b - a, .02)) + 2.6; X[ok, -2] = 1; X[:, -1] = t < ed[0]; return X
NB = 48; L = 1024
def _erb(n=NB, lo=70., hi=7600.): f = lambda x: 21.4 * np.log10(1 + .00437 * x); return (10 ** (np.linspace(f(lo), f(hi), n) / 21.4) - 1) / .00437
_t = np.arange(L) / FS; BANK = np.stack([_t ** 3 * np.exp(-2 * np.pi * 1.019 * 24.7 * (4.37 * c / 1000 + 1) * _t) * np.exp(2j * np.pi * c * _t) for c in _erb()]); BANK /= abs(np.fft.fft(BANK, 8192)).max(1)[:, None]
def cochleagram(y):
    """Envelope of 48 gammatone bands at 1 ms steps, compressed (log), 16 kHz sound set to one level."""
    y = np.asarray(y, float); a = y[abs(y) > .02 * abs(y).max()]; y = y / np.sqrt((a ** 2).mean()); n = len(y); N = int(2 ** np.ceil(np.log2(n + L))); e = abs(np.fft.ifft(np.fft.fft(y, N)[None] * np.fft.fft(BANK, N))[:, :n]); e = signal.sosfilt(signal.butter(2, 400, fs=FS, output='sos'), e, axis=1)[:, ::16].clip(1e-4); return np.log(e + 3e-3).T.astype('float32')
def pitch(y, lo=60, hi=400):
    """Times and pitch of the voiced 10 ms steps, from the correlation of 45 ms windows with their shifted copy."""
    y = np.asarray(y, float); y = signal.sosfiltfilt(signal.butter(4, [60, 1000], 'band', fs=FS, output='sos'), y); W = 720; n = max((len(y) - W) // 160, 0); w = np.hanning(W); T = []; F = []; top = np.sqrt((y ** 2).mean()); Rw = np.fft.irfft(abs(np.fft.rfft(w, 2048)) ** 2)
    for i in range(n):
        z = y[i * 160:i * 160 + W]
        if z.std() < .1 * top: continue
        r = np.fft.irfft(abs(np.fft.rfft((z - z.mean()) * w, 2048)) ** 2); r = r / r[0] / (Rw / Rw[0] + 1e-9); a, b = FS // hi, FS // lo; c = r[a:b] - .02 * np.log2(np.arange(a, b) / a); k = a + int(c.argmax())
        if r[k] > .5 and a < k < b - 1: d = .5 * (r[k - 1] - r[k + 1]) / (r[k - 1] - 2 * r[k] + r[k + 1]); T.append(i * .01 + .0225); F.append(FS / (k + d))
    return np.array(T), np.array(F)
def loudness(y, t):
    """Mean of the absolute sound in the 20 ms around each time, as SPARC measures it."""
    c = np.r_[0., np.cumsum(abs(np.asarray(y, float)))]; a = np.clip(np.round((t - .01) * FS).astype(int), 0, len(c) - 1); b = np.clip(np.round((t + .01) * FS).astype(int), 0, len(c) - 1); return (c[b] - c[a]) / 320
def item(words, ed, y, ema, loud=None, spk=None, name=None):
    """words, ed: sounds and their edges (s). y: 16 kHz sound. ema: SPARC's reading at 50 per second. loud is no longer used: loudness is measured here, at each 10 ms. Only the part from 80 ms before to 100 ms after the sounds is kept."""
    a = max(0., ed[0] - .08); k = int(round(a * 50)); a = k / 50; y = y[int(a * FS):int((ed[-1] + .1) * FS)]; ema = ema[k:]; ed = np.asarray(ed) - a; n = min(len(y) // 160, 2 * len(ema)); T = (np.arange(len(ema)) + .5) * .02; t = (np.arange(n) + .5) * .01; e = np.stack([np.interp(t, T, c) for c in ema.T], 1); e -= e.mean(0); tf, f = pitch(y); med = np.median(f) if len(f) else np.nan
    st = np.interp(t, tf, signal.medfilt(np.clip(12 * np.log2(f / med), -9, 12), 5)) / 3 if len(f) > 5 else np.zeros(n); l = loudness(y, t); l = np.maximum(np.log10(l / np.percentile(l, 95) + 1e-3), -2.5)
    return dict(name=name, spk=None if spk is None else spk.astype('float32'), words=words, ed=ed, d=np.diff(ed), plan=plan(words, ed, n).astype('float16'), m=np.concatenate([e, st[:, None], l[:, None]], 1).astype('float32'), h=cochleagram(y)[:n * 10].reshape(n, 10 * NB).astype('float16'), f0=med)
