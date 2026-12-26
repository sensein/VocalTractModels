"""Lips before and after the retracing, on the combined frames, with the points marked by an AI system. figure_lips.py OUT.png OLD.pkl"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from film import outline as O; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
P = np.load(f'{DATA}/lipflat.npy', mmap_mode='r'); S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); OLD = pickle.load(open(sys.argv[2], 'rb'))['parts']; M = json.load(open(pathlib.Path(__file__).parent / 'marks/lips.json'))
SHOW = [(957, '/u/ in "hə\'tu"'), (1659, '/u/ in sentence 2'), (1645, '/oʊ/ in sentence 2'), (1577, '/p/ in sentence 2'), (1170, '/i/ in "hi\'di"'), (439, '/s/ in "hə\'sɛ"')]; B = (326, 8, 410, 140); fr = lambda c: max(c[:, 0].max() for c in c)
plt.rcParams['font.family'] = 'DejaVu Sans'; fig, ax = plt.subplots(4, 6, figsize=(12.5, 13.6))
for j, (q, t) in enumerate(SHOW):
    k = q - 48; m = M[str(q)]; r = np.array(S[k])[:184, 300:424]; f = np.array(P[k]); f = np.clip((f - np.percentile(f[60:130, 40:92], 15) + .06) / .5, 0, 1); u, l = np.array(m['upper']), np.array(m['lower'])
    for i in range(4):
        a = ax[i, j]; a.imshow(np.clip((r - .22) / .45, 0, 1) if i == 0 else f, cmap='gray', vmin=0, vmax=1, interpolation='bicubic', extent=(299.5, 423.5, 183.5, -.5)); a.set(xlim=(B[0], B[2]), ylim=(B[3], B[1]), xticks=[], yticks=[]); [s.set_visible(False) for s in a.spines.values()]
        if i > 1:
            C = [p for n, p, _ in (OLD[k] if i == 2 else O.parts(k)) if n == 'Lips and chin'][:2]; [a.plot(*c.T, color='#ff7eb6' if i == 2 else '#ffb000', lw=2) for c in C]
            for c in (u, l): a.plot(*c.T, 'o', ms=3.4, mfc='white', mec='black', mew=.7)
            e = [(c[:, 0].max() - v[:, 0].max()) / 2.8 for c, v in zip(C, (u, l))]; a.text(.98, .97, f'upper {e[0]:+.1f} mm', transform=a.transAxes, color='white', ha='right', va='top', fontsize=9); a.text(.98, .03, f'lower {e[1]:+.1f} mm', transform=a.transAxes, color='white', ha='right', fontsize=9)
    ax[0, j].set_title(t, fontsize=9.5)
for i, t in enumerate(('Combined frame', 'Glare from the beam edge removed', 'Earlier trace', 'New trace')): ax[i, 0].set_ylabel(t, fontsize=10.5)
ax[0, 0].plot([330, 344], [135, 135], color='white', lw=2.5); ax[0, 0].text(337, 132, '5 mm', color='white', ha='center', fontsize=8.5)
h = [plt.Line2D([], [], color='#ff7eb6', lw=2, label='Earlier trace'), plt.Line2D([], [], color='#ffb000', lw=2, label='New trace'), plt.Line2D([], [], marker='o', ls='', mfc='white', mec='black', ms=5, label='Marked before retracing')]
fig.legend(handles=h, loc='lower center', ncol=3, frameon=False, fontsize=10); fig.text(.995, .982, 'Numbers: error of the most forward point (negative: too short)', ha='right', fontsize=8.5, color='#444444'); fig.subplots_adjust(.03, .035, .995, .955, .03, .03); fig.savefig(sys.argv[1], dpi=140)
