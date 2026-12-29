"""Mel-band distance to the recording for three synthesizers: LF pulses with constant loudness, LF with the recorded loudness,
and the vocal fold model driven by lung pressure and cricothyroid activation. Settings were chosen on the first group of items."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.compare_sound import *; from film.voice_fit import sentences; from film.tune_sound import TUNE; from multiprocessing import get_context
def one(q):
    T = cut(q); f0 = f0s(q, T); b = render(q, P0, f0=f0); s = render(q, P0, gain=loudness(q, T, b), f0=f0); v, c, p, fl = render_folds(q, PF, True); r = ref(q['t0'], len(s)); return dict(name=q['name'], d=[dist(z, r)[0] for z in (b, s, v)], y=v, lf=s, flow=fl, ct=c, ps=p)
if __name__ == '__main__':
    k, n = int(sys.argv[1]), int(sys.argv[2]); Q = (items() + sentences())[k::n]
    with get_context('spawn').Pool(4) as p: R = p.map(one, Q, chunksize=1)
    pickle.dump(R, open(f'{DATA}/sound_{k}.pkl', 'wb')); print([(r['name'], np.round(r['d'], 1).tolist()) for r in R])
