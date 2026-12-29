"""Audapter's own formant tracker on the voices of test/bench.js (section track).
   python test/audapter/compare.py PATH_TO_audapter_mex BENCH_DIR
Compiles lpc_formant.cpp from a clone of github.com/shanqing-cai/audapter_mex;
no Audapter source is stored here."""
import json, subprocess, sys, pathlib, tempfile, numpy as np
from scipy.signal import resample_poly
src, D = pathlib.Path(sys.argv[1]) / 'TransShiftMex', sys.argv[2]; here = pathlib.Path(__file__).parent; exe = tempfile.mkdtemp() + '/tracker'
subprocess.run(['g++', '-std=c++14', '-O2', '-fpermissive', '-w', '-include', 'cstring', f'-I{here}/stub', f'-I{src}', str(here / 'driver.cpp'), *[str(src / f) for f in ('lpc_formant.cpp', 'DSPF.cpp', 'utils.cpp')], '-o', exe], check=True)
I = json.load(open(f'{D}/track.json')); R = {}
for lift, name in ((0, 'Audapter, no liftering (its default)'), (None, 'Audapter, liftering')):
    for v in ('low', 'high'):
        E = []
        for i, o in enumerate(I):
            if o['v'] != v: continue
            y = resample_poly(np.fromfile(f'{D}/tr_{i}.f32', np.float32), 1, 3).astype(np.float32); w = lift if lift is not None else (50 if v == 'low' else 30)
            t = np.array([[float(q) for q in l.split()] for l in subprocess.run([exe, '17' if v == 'low' else '15', str(w), str(o['F'][0]), str(o['F'][1])], input=y.tobytes(), capture_output=True, check=True).stdout.decode().split('\n') if l])[105:255]
            t = t[t[:, 0] > 0]; E.append(np.abs(np.median(t, 0) / np.array(o['F'][:2]) - 1) * 100)
        E = np.array(E); R[f'{name}, {v} voice'] = dict(n=len(E), F1_median=np.median(E[:, 0]), F1_p90=np.percentile(E[:, 0], 90), F1_max=E[:, 0].max(), F2_median=np.median(E[:, 1]), F2_p90=np.percentile(E[:, 1], 90), F2_max=E[:, 1].max())
for v in ('low', 'high'):
    E = np.array([[abs(o['e1']), abs(o['e2'])] for o in I if o['v'] == v]) * 100; R[f'this page, {v} voice'] = dict(n=len(E), F1_median=np.median(E[:, 0]), F1_p90=np.percentile(E[:, 0], 90), F1_max=E[:, 0].max(), F2_median=np.median(E[:, 1]), F2_p90=np.percentile(E[:, 1], 90), F2_max=E[:, 1].max())
for k, r in R.items(): print(k, {a: round(float(b), 1) for a, b in r.items()})
json.dump({k: {a: float(b) for a, b in r.items()} for k, r in R.items()}, open(f'{D}/audapter.json', 'w'), indent=1)
