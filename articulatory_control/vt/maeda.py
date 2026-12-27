"""S. Maeda's time-domain synthesizer (vtsynth/ in this repository, built by S. Ghosh into VTsynth) driven by this model's airways, so that both synthesizers can be given the same input.

build() compiles the original file, unchanged, with a small bridge (maeda_bridge.cpp). synth takes the same input as vt/timedomain.py and, in addition, the glottal area over time: from the three-mass folds, or Fant's pulses as in VTsynth."""
import ctypes, pathlib, subprocess, os, tempfile, numpy as np
from scipy import signal, ndimage
HERE = pathlib.Path(__file__).parent; SO = pathlib.Path(os.environ.get('MAEDA_SO', pathlib.Path(tempfile.gettempdir()) / 'maeda_bridge' / 'maeda.so')); D = ctypes.c_double; I = ctypes.c_int; PD = np.ctypeslib.ndpointer(float, flags='C'); _lib = None
def build(src=None):
    src = pathlib.Path(src or HERE.parents[1] / 'vtsynth'); SO.parent.mkdir(exist_ok=True, parents=True); subprocess.run(['g++', '-O2', '-w', '-shared', '-fPIC', '-I', str(src), str(HERE / 'maeda_bridge.cpp'), str(src / 'vt_time.cpp'), '-o', str(SO)], check=True)
def lib():
    global _lib
    if _lib is None:
        if not SO.exists(): build()
        _lib = ctypes.CDLL(str(SO)); _lib.maeda_run.argtypes = [I, I, I, PD, PD, PD, PD, PD, I, PD, PD, D, I, D, I, I, I, I, I, I, I, PD, PD]
    return _lib
def fant(f0, ap, fs, oq=.36, cq=.26):
    """Glottal pulses of VTsynth (Fant): opening, closing, and closed part of each period. ap: peak area per sample."""
    n = len(f0); g = np.zeros(n); i = 0
    while i < n:
        T = int(fs / f0[i] + .5); t1, t2 = int(oq * T), int(cq * T); a = np.pi / t1; b = 1 / (1 - np.cos(a * t2)); k = np.arange(min(T, n - i)); g[i:i + len(k)] = np.where(k < t1, .5 * (1 - np.cos(a * k)), np.where(k < t1 + t2, np.maximum(1 - b + b * np.cos(a * (k - t1)), 0), 0)) * ap[i]; i += T
    return g
def synth(A, L, ps, ag, vel, nose, dt=.005, fs=16000, over=3, noise=1e-8, dyn=0, trachea=0, sinus=0, wallrad=1, loc=1, branch=23, close=.004, probe=4, full=False):
    """A, L, ps, vel per control step; ag per sample at fs."""
    T, N = A.shape; n = int((T - 1) * dt * fs); t = np.arange(n) / fs; tc = np.arange(T) * dt; tm = np.arange(int(T * dt / .001)) * .001; sm = lambda v: ndimage.gaussian_filter1d(np.interp(tm, tc, v), 2.); up = lambda v: np.interp(t, tm, sm(v)); a = np.stack([up(np.maximum(A[:, k], 0)) for k in range(N)], 1); a[a < close] = 0.; l = np.stack([up(np.maximum(L[:, k], .27)) for k in range(N)], 1); An, Ln = (np.ascontiguousarray(v, float) for v in nose); out = np.zeros(n); aux = np.zeros((n, 3)); c = np.ascontiguousarray
    d = lib().maeda_run(n, N, branch, c(a), c(l), c(np.resize(ag, n), float), c(up(ps)), c(np.maximum(up(vel), 0.)), len(An), An, Ln, fs, over, noise, dyn, 1, sinus, trachea, wallrad, loc, probe, out, aux); y = np.r_[out[d:], np.zeros(d)]; return (y, aux) if full else y
