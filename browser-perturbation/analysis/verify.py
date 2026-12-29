"""Measures from the exported sound against the behavior of the simulated speaker
that test/simulate.js wrote beside it.   python verify.py SESSION.zip"""
import json, sys, analyze as A, numpy as np
f = sys.argv[1]; T = {t['trial']: t for t in json.load(open(f.replace('.zip', '.truth.json')))}; m = A.main([f, '--boot', '0', '--formants', sys.argv[2] if len(sys.argv) > 2 else 'harmonic'])
real = A.track
def truth(S, t, which, method):
    q = np.array(T[int(t['trial'])]['log']); g = np.arange(0, t['duration_s'], A.DT); return g, np.interp(g, q[:, 0], q[:, {'f1': 1, 'f0': 2, 'f2': 3}[which]], left=np.nan, right=np.nan)
A.track = truth; k = A.main([f, '--boot', '0']); A.track = real
if 'E1' in m:
    for c in ('all', 'up', 'down'): print(c, {q: (round(m['E1'][c][q], 1), round(k['E1'][c][q], 1)) for q in ('comp_300ms', 'comp_end', 'latency_ms')}, '(measured, true)')
else:
    print({q: (round(m['E2'][q], 1), round(k['E2'][q], 1)) for q in ('adaptation', 'aftereffect', 'washout_end')}, '(measured, true)')
    a, b = np.array(m['E2']['E2']), np.array(k['E2']['E2']); print('rms difference per trial, % of shift: early', np.sqrt(np.nanmean((a - b)[:, 0] ** 2)).round(1), 'middle', np.sqrt(np.nanmean((a - b)[:, 1] ** 2)).round(1))
