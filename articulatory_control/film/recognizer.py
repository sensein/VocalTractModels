"""A speech recognizer with a large vocabulary (PocketSphinx, US English model that comes with the package) as a listener that knows nothing of the film.

words: free recognition of words. sounds: free recognition of sounds, which its language model helps less. Each recording is heard in several slightly changed copies (rate, tilt), because one hearing of a short sentence is noisy; counts are means over the copies."""
import numpy as np, re
from scipy import signal
from pocketsphinx import Decoder, get_model_path
SR = 16000; ARPA = dict(zip('i ɪ ɛ æ ɑ ʌ ə ɔ ʊ u ɚ aɪ oʊ p t k b d g s z ʃ v ð h l n w j m f r θ eɪ'.split(), 'IY IH EH AE AA AH AH AO UH UW ER AY OW P T K B D G S Z SH V DH HH L N W Y M F R TH EY'.split()))
COPIES = [(1., 0.), (.94, 0.), (1.06, 0.), (1., 3.), (1., -3.), (1.1, 0.), (.97, 2.), (1.03, -2.)]
_W = Decoder(samprate=SR, loglevel='FATAL'); _P = Decoder(samprate=SR, loglevel='FATAL', lm=None, allphone=get_model_path('en-us/en-us-phone.lm.bin'), beam=1e-20, pbeam=1e-20, lw=2.0)
def copy(x, fs, rate, tilt):
    y = signal.resample(x, int(len(x) * SR / fs / rate)); f = np.fft.rfftfreq(len(y), 1 / SR)
    if tilt: y = np.fft.irfft(np.fft.rfft(y) * 10 ** (tilt * np.log2(np.clip(f, 250, 6000) / 1000) / 20), len(y))
    y = np.r_[np.zeros(3200), y, np.zeros(3200)] + np.random.default_rng(0).normal(size=len(y) + 6400) * 1e-3 * np.sqrt((y ** 2).mean()); return (y / abs(y).max() * .7 * 32767).astype('int16').tobytes()
def run(d, b): d.start_utt(); d.process_raw(b, full_utt=True); d.end_utt(); return d
def words(x, fs, n=len(COPIES)): return [[] if (h := run(_W, copy(x, fs, *c)).hyp()) is None else [re.sub(r'\(\d+\)', '', w).lower() for w in h.hypstr.split()] for c in COPIES[:n]]
def sounds(x, fs, n=len(COPIES)): return [[s.word for s in run(_P, copy(x, fs, *c)).seg() if s.word.isalpha() and s.word != 'SIL'] for c in COPIES[:n]]
def align(r, h):
    """Pairs of reference and heard items along the cheapest path; None for a missing one."""
    n, m = len(r), len(h); D = np.zeros((n + 1, m + 1)); D[:, 0] = np.arange(n + 1); D[0] = np.arange(m + 1)
    for i in range(n):
        for j in range(m): D[i + 1, j + 1] = min(D[i, j] + (0 if r[i] == h[j] else 1.2), D[i, j + 1] + 1, D[i + 1, j] + 1)
    i, j, o = n, m, []
    while i or j:
        if i and j and np.isclose(D[i, j], D[i - 1, j - 1] + (0 if r[i - 1] == h[j - 1] else 1.2)): i -= 1; j -= 1; o.append((r[i], h[j], i))
        elif i and np.isclose(D[i, j], D[i - 1, j] + 1): i -= 1; o.append((r[i], None, i))
        else: j -= 1; o.append((None, h[j], None))
    return o[::-1]
ALIKE = {}
for w_, p_ in ((l.split()[0], tuple(re.sub(r'\d', '', q) for q in l.split()[1:])) for l in open(get_model_path('en-us/cmudict-en-us.dict'))): ALIKE.setdefault(re.sub(r'\(\d+\)', '', w_), set()).add(p_)
def same(a, b): return a == b or bool(ALIKE.get(a, set()) & ALIKE.get(b, set()))          # words that sound alike count as the same
def right_words(ref, heard, content=None):
    """Number of reference words found in order; spelling ignored."""
    cls = {w: next((v for v in ref if same(w, v)), w) for w in heard}; P = align(ref, [cls[w] for w in heard]); ok = [i for a, b, i in P if a is not None and a == b]; return len(ok) if content is None else sum(bool(content[i]) for i in ok)
def right_sounds(ref, heard): P = align(ref, heard); k = sum(a == b for a, b, _ in P); return k, sum(a is None for a, _, _ in P)
