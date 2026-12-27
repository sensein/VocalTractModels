"""Delay of the sound behind the picture, changing evenly within a sentence. sound time - LAG gives film time, and film time + LAG gives sound
time, for numbers and arrays. Fitted by film/lag_drift.py; the items are short enough for one value each (results/sync.npz)."""
import numpy as np
class Lag:
    __array_ufunc__ = None
    def __init__(self, t0, l0, t1, l1): self.b = (l1 - l0) / (t1 - t0); self.a = l0 - self.b * t0; self.ends = (t0, l0, t1, l1)
    def at(self, sound): return self.a + self.b * np.asarray(sound)
    def __rsub__(self, sound): return np.asarray(sound) - self.at(sound) if np.ndim(sound) else float(sound - self.at(sound))
    def __radd__(self, film): r = (np.asarray(film) + self.a) / (1 - self.b); return r if np.ndim(film) else float(r)
    def shifted(self, d): t0, l0, t1, l1 = self.ends; return Lag(t0, l0 + d, t1, l1 + d)
    def __repr__(self): return 'Lag(%.2f: %.3f, %.2f: %.3f)' % self.ends
