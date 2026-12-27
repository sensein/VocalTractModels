"""Distance between synthetic and recorded sound: mean absolute difference of mel band levels (dB) where the recording is
above its noise, after one overall gain. Synthesis settings are chosen on 8 items and reported on the other 18 and the sentences."""
import sys, pathlib, pickle, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np; from scipy import signal
from vt.synth import *; from film.audio import load
from film.sentences import f0_track
Y, fs = load(); BANDS = 36
def melfb(n=1024, sr=FS, lo=90, hi=5200, B=BANDS):
    m = lambda f: 2595 * np.log10(1 + f / 700); e = 700 * (10 ** (np.linspace(m(lo), m(hi), B + 2) / 2595) - 1); f = np.fft.rfftfreq(n, 1 / sr); return np.array([np.interp(f, [e[i], e[i + 1], e[i + 2]], [0, 1, 0]) / max(np.interp(f, [e[i], e[i + 1], e[i + 2]], [0, 1, 0]).sum(), 1e-9) for i in range(B)])
FB = melfb()
def mel(s):
    f, t, S = signal.stft(s, FS, nperseg=320, noverlap=240, nfft=1024, boundary=None); return 10 * np.log10(FB @ np.abs(S) ** 2 + 1e-12)
def ref(t0, n): return np.interp(t0 + np.arange(n) / FS, np.arange(len(Y)) / fs, Y)
NOISE = np.median(mel(ref(45.6, FS)), 1)
def f0s(q, T):
    a = q['t0']; t, f, v = f0_track(Y, fs, a + .02, a + T * .005 - .02); return np.interp(a + np.arange(T) * .005, t, f)
def dist(s, r, w=None):
    a, b = mel(s), mel(r); n = min(a.shape[1], b.shape[1]); a, b = a[:, :n], b[:, :n]; ok = b > NOISE[:, None] + 8; fl = NOISE[:, None] + 3; g = np.median((b - a)[ok]); a = np.maximum(a + g, fl); return np.abs(a - b)[ok].mean(), g, (b - a, ok)
def loudness(q, T, base, wn=61):
    """Slow gain (about 0.3 s) that follows the recorded level: phrase-level pressure and adduction changes."""
    r = ref(q['t0'], len(base)); e = lambda s: 10 * np.log10(np.convolve(s ** 2, np.ones(400) / 400, 'same')[::80][:T] + 1e-9); d = e(r) - e(base); ok = (e(r) > e(r).max() - 25) & (e(base) > e(base).max() - 25); k = np.hanning(wn); num = np.convolve(np.where(ok, d, 0), k, 'same'); den = np.convolve(ok.astype(float), k, 'same'); g = np.interp(np.arange(T), np.where(den > 1)[0], (num / np.maximum(den, 1e-6))[den > 1]); return 10 ** (np.clip(g - np.median(g[ok]), -15, 10) / 20)
def items(): return sum([pickle.load(open(f'{DATA}/opt_items_{p}.pkl', 'rb')) for p in range(3)], [])
def cut(q): return min(q['vend'] + 34, len(q['x']))
def render(q, par, gain=None, f0=None):
    T = cut(q); f0 = f0s(q, T) if f0 is None else f0; return synth(q['x'][:T], q['av'][:T], q['af'][:T], q['ah'][:T], q['m'][:T], f0, par, gain=gain)
def controls(name):
    """Pressure and cricothyroid tracks from film/voice_fit.py; pressure rises before the first and falls after the last voiced frame."""
    V = pickle.load(open(f'{DATA}/voice.pkl', 'rb')); i = [o['name'] for o in V['O']].index(name); o = V['O'][i]; T = o['T']; c, p = V['ct'][i][:T].copy(), V['ps'][i][:T].copy(); w = np.where(o['ok'])[0]; a, b = w[0], w[-1]; k = np.arange(T); c[:a], c[b:] = c[a], c[b]; p[:a], p[b:] = p[a], p[b]
    p = p * np.clip((k - a + 30) / 12, 0, 1) * np.exp(-np.maximum(k - max(b, min(o['vend'], T - 1)), 0) * .005 / .04); return c, p
def render_folds(q, par, ret=False):
    """Everything from control signals: breathing pressure and cricothyroid tension replace F0 and the gain."""
    from vt.folds import Larynx; from film.voice_fit import SPK, TA, LC
    T = cut(q); c, p = controls(q['name']); X = q['x'][:T]; po = np.minimum(q['p'][:T] * p / 7, p); n = 2 * T * int(FS * .0025); d, op, mean = fold_voice(c, p, X[:, 10], po, n, ta=TA, lc=LC, an=Larynx(**SPK), fa=par['fa'], lead=par['lead']); g = (p / 7) ** 1.5; s = synth(X, (q['av'][:T] > 0) * 1., q['af'][:T], q['ah'][:T], q['m'][:T], np.full(T, 100.), par, gain=g, src=(d, op), shape=None if 'shape' not in q else [v[:T] for v in q['shape']]); return (s, c, p, mean) if ret else s
