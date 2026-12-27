"""Copy the model's time series and the traces to the viewer's folder, with plain arrays only (a sentence's changing delay becomes four numbers).
viewer_inputs.py FOLDER"""
import sys, pathlib, pickle, shutil, glob; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA; from film.lags import Lag; import numpy as np
def plain(o):
    if isinstance(o, Lag): return dict(sound_1=o.ends[0], delay_1=o.ends[1], sound_2=o.ends[2], delay_2=o.ends[3])
    if isinstance(o, dict): return {k: plain(v) for k, v in o.items()}
    if type(o) in (list, tuple): return type(o)(plain(v) for v in o)
    return o
if __name__ == '__main__':
    out = pathlib.Path(sys.argv[1])
    for n in [f'mc_{i}' for i in range(26)] + ['opt_items_0', 'opt_items_1', 'opt_items_2', 'opt_sent0_film', 'opt_sent1_film', 'fit_film', 'voice', 'muscles']: pickle.dump(plain(pickle.load(open(f'{DATA}/{n}.pkl', 'rb'))), open(out / f'{n}.pkl', 'wb'))
    import film.outline as O; from film.overlay import raw, S0, jaw; from film.contour import whole; P, se, seen = whole(); N = len(P); r = lambda a: np.stack([raw(a[k], k) for k in range(N)]).astype('f4'); J = [jaw(k) for k in range(N)]; m = max(map(len, J)); J = np.stack([np.vstack([j, np.repeat(j[-1:], m - len(j), 0)]) for j in J])
    np.savez_compressed(out / 'tongue.npz', frame=np.arange(N) + S0, contour_px=r(P), se_mm=(se / 2.8).astype('f4'), seen=seen, mental_spine_px=r(O.SPINE[:, None])[:, 0], jaw_px=r(J))          # activations of the deformable tongue stay out until they are checked against recorded muscle activity
    print({k: v.shape for k, v in np.load(out / 'tongue.npz').items()})
