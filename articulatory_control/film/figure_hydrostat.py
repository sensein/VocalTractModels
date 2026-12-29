"""The deformable tongue on the film: mesh, traced contour, and muscles in six frames. figure_hydrostat.py OUT.png"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.fit_hydrostat import *; from film.tongue_net import starts; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
if __name__ == '__main__':
    m = make(); K, X, A = starts(); G = np.load(f'{DATA}/G.npy', mmap_mode='r'); F = targets(); L = {'t': "/t/ in hə'tɑ", 'g': '/g/ in higi', 'ɑ': '/ɑ/ in hɑt', 'ɛ': '/ɛ/ in hɛt', 's': "/s/ in hə'sɑ", 'k': '/k/ in hɛk'}; E = np.array(m.quad); fig, ax = plt.subplots(2, 3, figsize=(15, 10.9)); want = [(279, L['t']), (517, L['s']), (640, L['k']), (1248, L['g']), (594, L['ɛ']), (713, L['ɑ'])]
    for x, (f, t) in zip(ax.ravel(), want):
        i = np.abs(K + 48 - f).argmin(); k = int(K[i]); g = np.array(G[k], float)[0:235, 95:365]; lo, hi = np.percentile(g, [2, 99.3]); x.imshow(g, cmap='gray', vmin=lo, vmax=hi, extent=(94.5, 364.5, 234.5, -.5)); P = px(X[i])
        for e in E: q = P[np.r_[e, e[0]]]; x.plot(*q.T, color='#e8a27c', lw=.6, alpha=.8)
        x.plot(*LINE[k].T, color='#50ff50', lw=2); x.plot(*OL.SPINE[k], 'o', mfc='none', mec='#ff6e6e', ms=9, mew=2); d = np.median(np.load(f'{DATA}/fe/t0.npz')['d'][0]) if False else None
        a = A[i]; o = [j for j in np.argsort(-a)[:4] if a[j] > .04]; x.set_title(f'{t}, frame {k + 48}\n' + ('\n'.join(', '.join(f'{MUS[j]} {100 * a[j]:.0f}%' for j in o[q:q + 2]) for q in (0, 2) if o[q:q + 2])), fontsize=9, loc='left'); x.set_xticks([]); x.set_yticks([])
    fig.suptitle('Deformable tongue (orange mesh), traced contour (green), and root of the genioglossus (red), with the strongest muscles', fontsize=12, y=.99); fig.tight_layout(rect=(0, 0, 1, .97), h_pad=2); fig.savefig(sys.argv[1], dpi=110)
