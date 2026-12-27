"""Single film frames of one closure: the frame, the frame without the shadows of the skull and jaw, the earlier trace, and the free contour, with
the reduced description over it when given. figure_flap.py OUT.png OLD.pkl FIRST LAST TITLE [reduced.npz]"""
import sys, pathlib, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.free_contour import *; import film.outline as O; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from film.jaw_exact import mat; from film.overlay import jaw
G = np.load(f'{DATA}/G.npy', mmap_mode='r'); R = np.load(f'{DATA}/single_s1.npy', mmap_mode='r'); old = pickle.load(open(sys.argv[2], 'rb')); import os; Z = np.load(f"{DATA}/tongue_free_{os.environ.get('WHICH', 'all')}.npz"); a, b = int(sys.argv[3]), int(sys.argv[4]); red = np.load(sys.argv[6])['P'] if len(sys.argv) > 6 else None
B = (176, 336, 8, 112); fr = range(a, b + 1); n = len(fr); plt.rcParams['font.family'] = 'DejaVu Sans'; fig, ax = plt.subplots(n, 4, figsize=(12.4, 2.12 * n + .75))
SEEN = lambda sd: sd < 1.9
for i, f in enumerate(fr):
    k = f - 48; g = np.array(G[k]); g = cv2.GaussianBlur(g, (0, 0), .6); c = g[B[2]:B[3], B[0]:B[1]]; r = np.array(R[k]); H = ax[i]
    H[0].imshow(g, cmap='gray', vmin=np.percentile(c, 2), vmax=np.percentile(c, 98), interpolation='bicubic'); [h.imshow(r, cmap='gray', vmin=-.1, vmax=.17, interpolation='bicubic', extent=(X0 - .5, X0 + r.shape[1] - .5, Y0 + r.shape[0] - .5, Y0 - .5)) for h in H[1:]]
    for h in H: h.set(xlim=(B[0], B[1]), ylim=(B[3], B[2]), xticks=[], yticks=[]); [s.set_visible(False) for s in h.spines.values()]
    [h.plot(*O.HARD.T, color='#9fd8e8', lw=1) for h in H[2:]]; H[2].plot(*old['TP'][k][:old['NT'][k]].T, color='#ff7eb6', lw=1.8); P, sd = Z['P'][k], Z['sd'][k].max(1); H[3].plot(*P.T, color='#ffb000', lw=1.8, ls=(0, (2.5, 1.6))); s = SEEN(Z['raw_sd'][k]) & SEEN(sd * 1.0)
    for j in range(len(P) - 1):
        if s[j] and s[j + 1]: H[3].plot(*P[j:j + 2].T, color='#ffb000', lw=2.2, solid_capstyle='round')
    if red is not None: H[3].plot(*red[k].T, color='#4fd1ff', lw=1.1)
    H[0].text(.015, .96, f'Frame {f}', transform=H[0].transAxes, color='white', va='top', fontsize=9.5)
for h, t in zip(ax[0], ('Film, single frame', 'Skull, teeth, and jaw removed', 'Trace on the web page', 'Free contour (dashed: hidden or unsure)' + ('' if red is None else '\nblue: simplified'))): h.set_title(t, fontsize=10.5)
ax[-1, 0].plot([182, 210], [106, 106], color='white', lw=2.5); ax[-1, 0].text(196, 103, '1 cm', color='white', ha='center', fontsize=8.5); fig.suptitle(sys.argv[5], x=.005, y=.995, ha='left', fontsize=12); fig.subplots_adjust(.003, .003, .997, 1 - .62 / (2.12 * n + .75), .02, .02); fig.savefig(sys.argv[1], dpi=110)
