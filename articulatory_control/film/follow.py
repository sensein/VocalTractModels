"""How well the model's tongue follows the traced one in the sentences: distance along the model's gridlines, and the share of frame-to-frame
movement that is kept. For the shape nearest to each traced frame (four tongue parameters), and for the path produced through the articulators.
follow.py PATHS.pkl ... (one per sentence), results printed"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.traced_shapes import *; from film.sentences import FX, FT; from vt.geometry import *
XF = 4. * (np.arange(N_FR) + .5) / N_FR; TH = np.pi - (np.arange(N_POL) + .5) / N_POL * np.pi / 2; OUT = -KNS.phar_x + (KNS.pal_y[0] + KNS.phar_x) * (np.arange(N_POL) + .5) / N_POL
def grid(P):
    """Traced surface (film pixels, root to tip) on the polar and front gridlines: distance from the model's outer wall, cm; NaN in front of the tip."""
    tg = cm(P); a = OUT - cross_polar(tg, TH); up = tg[np.argmax(tg[:, 1]):]; up = up[np.argsort(up[:, 0])]; b = np.interp(XF, KNS.pal_x, KNS.pal_y) - np.interp(XF, up[:, 0], up[:, 1]); b[XF > up[-1, 0]] = np.nan; return np.r_[a, b]
MOD = jax.jit(jax.vmap(lambda x: widths(x, KNS)[N_PH:N_PH + N_POL + N_FR]))
def compare(T, M, fr, front=N_POL // 2):
    """T, M (frames, gridlines); from the top of the tongue forward."""
    d = (M - T)[:, front:] * 10; dT, dM = np.diff(T, axis=0)[:, front:] * 10, np.diff(M, axis=0)[:, front:] * 10; ok = np.isfinite(dT) & np.isfinite(dM); big = ok & (np.abs(dT) > 2.); return dict(mm=np.nanpercentile(np.abs(d), [50, 90]).round(2).tolist(), kept=round(float((dT[big] * dM[big]).sum() / (dT[big] ** 2).sum()), 2), fast_share=round(float(big.sum() / ok.sum()), 2))
def path_at_frames(q, k): t = (k + 48) / 30.005 + q['lag'] - q['t0']; i = np.arange(len(q['x'])) * .005; return np.stack([np.interp(t, i, q['x'][:, j]) for j in range(q['x'].shape[1])], 1)
def main(files, trace=None):
    out = {}
    for n, f in enumerate(files):
        q = pickle.load(open(f, 'rb')); a, b = q['t0'] + .12 - q['lag'], q['t0'] + q['vend'] * .005 - q['lag']; k = np.arange(int(a * 30.005) - 47, int(b * 30.005) - 48); T = np.stack([grid((trace or (lambda j: OL.TP[j][:OL.NT[j]]))(j)) for j in k]); x = path_at_frames(q, k); g = x.copy(); g[:, :5] = FX[k, :5]; g[:, 9] = FX[k, 9]
        out[f'sentence {n + 1}'] = dict(nearest_shape=compare(T, np.array(MOD(jnp.array(g))), k), path=compare(T, np.array(MOD(jnp.array(x))), k))
    return out
if __name__ == '__main__':
    for a, b in main(sys.argv[1:]).items(): print(a, b)
