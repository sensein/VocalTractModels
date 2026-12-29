"""Alignment of picture and sound, item by item.

A ridge map from film features (lips, jaw, tongue body, velum) to the band
energies is trained on the other items and slid against each item. The common
offset is anchored by the labial closures of the /p/ items.
"""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.fit_geometry import *; from film.events import segment
def features():
    M = load(); G = np.load(f'{DATA}/G.npy', mmap_mode='r'); k = np.degrees(M['ang']) > 98
    tb, s = fit_all(M['jaw'], M['X'][:, k], M['Y'][:, k], M['rx'], M['ry'], KNS); M['tb_contour'] = np.array(tb); M['fit_sd'] = np.array(s)
    b = np.load(f'{DATA}/body.npz')['c']; ja = M['jaw'] - .7; an = KNS                # arc tracker -> tongue body parameters
    M['tb'] = np.c_[4 + (b[:, 0] - 335) / PX - an.c0x + .15 * ja, 1.6 - (b[:, 1] - 70) / PX - an.c0y + .5 * ja]
    M['tb_diff'] = np.hypot(*(M['tb'] - M['tb_contour']).T)
    import film.outline as OL; from film.track_lip_outline import opening; from film.traced_shapes import fit_tongue          # the whole outline replaces the first traces
    g, front, fu = opening(OL.Q['Z'], OL.Q['L']); U = OL.LIPS[0]; M['gap'] = g; M['up'] = (70 - np.where((U[..., 0] > 338) & (U[..., 0] < 366), U[..., 1], -99).max(1)) / PX; M['lip_front'] = front; M['lip_front_up'] = fu; M['port'] = OL.port(); M['larynx'] = -OL.LARX[:, 1] / PX; M['larynx'] = M['larynx'] - np.median(M['larynx'])
    yr = 70 - (M['ry'] - 1.6) * PX; M['rx'] = np.stack([4 + (np.interp(yr, *(lambda r: (r[::-1, 1], r[::-1, 0]))(OL.TP[k][:max(int(np.argmax(np.diff(OL.TP[k][:OL.NT[k], 1]) > -.15)), 6)])) - 335) / PX for k in range(len(OL.TP))])          # tongue root from the whole outline
    from film.jaw_exact import mat; J = np.load(f'{DATA}/jaw_exact.npz'); L0 = np.r_[np.load(f'{DATA}/layers.npz')['L0'], 1.]; y = [np.array([(mat(p, None) @ L0)[1] for p in J[n]]) for n in ('p', 'p_smooth')]; M['jaw'] = M['jaw'] + (y[0] - y[1]) / PX          # jaw height of the single frame
    q, res = fit_tongue(M['jaw'], M['larynx']); M['tb'] = q[:, :2]; M['tip'] = q[:, 2:]; M['fit_res'] = res; M['tb_diff'] = res
    M['nas'] = np.array(G[:, 40:100, 92:125]).mean(1).min(1); return M
def main():
    M = features(); y, fs, (lo, mid, hi), items = segment(); T = len(lo)
    X = np.c_[M['gap'], np.minimum(M['gap'], .6), M['jaw'], M['tb'], M['nas'] * 5, M['tb'][:, 1] ** 2, M['hy'], M['X'][:, ::9]]
    dX = np.gradient(X[:, :6], axis=0); X = np.c_[X, dX]; X = (X - X.mean(0)) / X.std(0)
    ed = np.maximum(np.c_[lo, mid, hi], [-60, -62, -72]); w = np.hanning(33); w /= w.sum(); ed = np.stack([np.convolve(e, w, 'same') for e in ed.T], 1); ed = (ed - ed.mean(0)) / ed.std(0)
    fi = [np.where((M['t'] > it['start'] * .001 - .35) & (M['t'] < it['end'] * .001 + .3))[0] for it in items]
    lags = np.arange(-.20, .351, .01); lag = np.interp([i['start']*.001 for i in items],[0,9,18.6,60],[-.03,-.03,.18,.2])          # audio time = film time + lag... see below
    aud = lambda idx, l: ed[np.clip(((M['t'][idx] + l) * 1000).astype(int), 0, T - 1)]
    for it_ in range(12):
        new = lag.copy(); cost = np.zeros((len(items), len(lags)))
        for j in range(len(items)):
            tr = np.concatenate([fi[i] for i in range(len(items)) if i != j]); Y = np.concatenate([aud(fi[i], lag[i]) for i in range(len(items)) if i != j])
            A = np.c_[X[tr], np.ones(len(tr))]; W = np.linalg.solve(A.T @ A + 30 * np.eye(A.shape[1]), A.T @ Y); P = np.c_[X[fi[j]], np.ones(len(fi[j]))] @ W
            cost[j] = [((P - aud(fi[j], l)) ** 2).mean() for l in lags]; new[j] = lags[cost[j].argmin()]
        if np.abs(new - lag).max() < .011: break
        lag = np.median([new, lag, new], 0)
    return M, lag, cost, lags, items
if __name__ == '__main__':
    from film.audio import ITEMS
    M, lag, cost, lags, items = main(); E = json.load(open('results/film_events.json'))
    print('raw lag (sound later than picture, s):', dict(zip(ITEMS, lag.round(2))))
    print('variance unexplained at best lag', cost.min(1).round(2).tolist())
    # labial anchor: middle of audio closure against middle of the lip-gap minimum
    an = []
    for j, e in enumerate(E):
        if e['item'] in ("hə'pɛ", "hə'pɑ", "hə'pɛn", "hɛp", "hɑp"):
            c = (e['clo'] + .5 * e['closure']) * .001 if 'closure' in e else .5 * (e['clo2'] + e['burst2']) * .001
            k = np.where(abs(M['t'] - c + .1) < .22)[0]; g = M['gap'][k]; low = k[g < g.min() + .12]; j0 = int(k[g.argmin()]); q = np.interp(np.arange(j0 - 8, j0 + 8.01, .05), np.arange(len(M['gap'])), M['gap']) < .15; h = 160; a0 = h - np.argmin(q[:h + 1][::-1]); b0 = h + np.argmin(q[h:]); mid = np.interp(j0 - 8 + (a0 + b0) / 2 * .05, np.arange(len(M['t'])), M['t']); print(e['item'], 'audio closure mid %.3f' % c, 'film closure mid %.3f' % mid, 'length sound %.3f film %.3f' % ((e['closure'] if 'closure' in e else e['burst2'] - e['clo2']) * .001, (b0 - a0) * .05 / 30.005), 'lag %.3f' % (c - mid), 'gap min %.2f' % g.min(), 'n frames', len(low), 'ridge lag', lag[j]); an.append((c - mid, lag[j]))
    an = np.array(an); off = float((an[:, 1] - an[:, 0]).mean()); print('offset removed (mean over the 5 labial closures)', round(off, 3), 'each', (an[:, 1] - an[:, 0]).round(3)); np.savez('results/sync.npz', lag=lag - off, ridge=lag, anchors=an[:, 0])
    np.savez(f'{DATA}/features.npz', **{k: v for k, v in M.items() if k != 'S'})
