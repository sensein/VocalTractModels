"""One closure frame by frame: the film, the film without teeth and jaw, what each frame has that a frame with the tongue elsewhere lacks, and the free contour.
figure_motion.py OUT.png FRAME[-OTHER],... TITLE"""
import sys, pathlib, os; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.free_contour import *; import film.outline as O; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
G = np.load(f'{DATA}/G.npy', mmap_mode='r'); R = np.load(f'{DATA}/single_s1.npy', mmap_mode='r'); Z = np.load(f"{DATA}/tongue_free_{os.environ.get('WHICH', 'all')}.npz"); B = (196, 332, 20, 112); plt.rcParams['font.family'] = 'DejaVu Sans'
def moved(k):
    """The nearest frame, earlier or later, in which the picture around the tip has changed clearly."""
    c = lambda q: np.array(R[q])[48:92, 187:217]
    for j in range(2, 9):
        for q in (k + j, k - j):
            if np.abs(c(q) - c(k)).mean() > .045: return q
    return k + 6
SURE = np.where(np.arange(46) < 24, 1.9, np.where(np.arange(46) < 34, 2.2, 3.6))          # below these spreads nine tenths of held-out marks lie within about 1 mm
def draw(ax, P, s):
    for j in range(len(P) - 1): ax.plot(*P[j:j + 2].T, color='#ffb000', lw=2.1 if s[j] and s[j + 1] else 1.5, ls='-' if s[j] and s[j + 1] else (0, (1.2, 1.2)), solid_capstyle='round')
if __name__ == '__main__':
    PAIR = [[int(x) for x in q.split('-')] for q in sys.argv[2].split(',')]; fr = [q[0] for q in PAIR]; n = len(fr)
    fig, ax = plt.subplots(n, 4, figsize=(12.4, 2.12 * n + .55))
    for i, f in enumerate(fr):
        k = f - 48; g = cv2.GaussianBlur(np.array(G[k]), (0, 0), .7); c = g[B[2]:B[3], B[0]:B[1]]; q = PAIR[i][1] - 48 if len(PAIR[i]) > 1 else moved(k); r = np.array(R[k]); D = r - np.array(R[q]); H = ax[i]; E = (X0 - .5, X0 + r.shape[1] - .5, Y0 + r.shape[0] - .5, Y0 - .5); P = np.vstack([O.TP[k], O.UNDER[k][1:]])
        H[0].imshow(g, cmap='gray', vmin=np.percentile(c, 2), vmax=np.percentile(c, 98), interpolation='bicubic'); H[1].imshow(r, cmap='gray', vmin=-.1, vmax=.17, interpolation='bicubic', extent=E); H[2].imshow(D, cmap='gray', vmin=-.14, vmax=.2, interpolation='bicubic', extent=E); H[3].imshow(r, cmap='gray', vmin=-.1, vmax=.17, interpolation='bicubic', extent=E)
        for h in H: h.set(xlim=(B[0], B[1]), ylim=(B[3], B[2]), xticks=[], yticks=[]); [s.set_visible(False) for s in h.spines.values()]
        [h.plot(*O.HARD.T, color='#9fd8e8', lw=1) for h in H[1:]]; draw(H[3], P, Z['raw_sd'][k] < SURE); H[3].plot(*P[TIP], 'o', color='white', ms=4.5); H[0].text(.015, .96, f'Frame {f}', transform=H[0].transAxes, color='white', va='top', fontsize=9.5); H[2].text(.015, .96, f'minus frame {q + 48}', transform=H[2].transAxes, color='white', va='top', fontsize=9)
    for h, t in zip(ax[0], ('Film, single frame', 'Teeth and jaw removed', 'What has moved', 'Free contour (dashed: unsure; dot: tip)')): h.set_title(t, fontsize=10.5)
    ax[-1, 1].plot([200, 228], [107, 107], color='white', lw=2.5); ax[-1, 1].text(214, 104.5, '1 cm', color='white', ha='center', fontsize=8.5); fig.suptitle(sys.argv[3], x=.005, y=.998, ha='left', fontsize=12); fig.subplots_adjust(.003, .003, .997, 1 - .56 / (2.12 * n + .55), .02, .02); fig.savefig(sys.argv[1], dpi=105)
