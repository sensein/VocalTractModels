"""Velum before and after the retracing, on the combined frames, with the points marked by an AI system. figure_velum.py OUT.png OLD.pkl"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from film import outline as O; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); OLD = pickle.load(open(sys.argv[2], 'rb'))['parts']; M = {}
for f in ('velum', 'tract'): M.update({k: v for k, v in json.load(open(pathlib.Path(__file__).parent / f'marks/{f}.json')).items() if k != 'note'})
SHOW = [(730, 'At rest, port open'), (1120, '/n/ in "hə\'pɛn", port open'), (437, '/s/ in "hə\'sɛ", port shut'), (912, '/ʊ/ in "hə\'tʊ", port shut'), (672, '/ɑ/ in "hɑp", port shut')]; B = (84, 8, 184, 142)
fig, ax = plt.subplots(3, 5, figsize=(12.5, 10.6)); plt.rcParams['font.family'] = 'DejaVu Sans'
for j, (q, t) in enumerate(SHOW):
    k = q - 48; r = cv2.GaussianBlur(np.array(S[k]), (0, 0), .9); r = r - cv2.GaussianBlur(r, (0, 0), 16); im = np.clip(.46 + r / .15, 0, 1)
    for i in range(3):
        a = ax[i, j]; a.imshow(im, cmap='gray', vmin=0, vmax=1, interpolation='bicubic'); a.set(xlim=(B[0], B[2]), ylim=(B[3], B[1]), xticks=[], yticks=[]); [s.set_visible(False) for s in a.spines.values()]
        if i:
            for n, P, seen in (OLD[k] if i == 1 else O.parts(k)):
                c = {'Velum': '#ffb000', 'Rear pharyngeal wall': '#ff7eb6', 'Tongue surface': '#7fd4ff'}.get(n)
                if c: seen = np.broadcast_to(np.asarray(seen, bool), (len(P),)) if np.ndim(seen) else np.full(len(P), bool(seen)); a.plot(*np.where(seen[:, None], P, np.nan).T, color=c, lw=1.8); a.plot(*P.T, color=c, lw=1.1, ls=(0, (2, 2)))
            m = M[str(q)]; p = np.array(m['rear'] + m['front']); a.plot(*p.T, 'o', ms=3.6, mfc='white', mec='black', mew=.7)
    ax[0, j].set_title(t, fontsize=9.5)
for i, t in enumerate(('Picture', 'Earlier trace', 'New trace')): ax[i, 0].set_ylabel(t, fontsize=11)
ax[2, 0].plot([140, 168], [137, 137], color='white', lw=2.5); ax[2, 0].text(154, 134, '1 cm', color='white', ha='center', fontsize=8.5)
h = [plt.Line2D([], [], color=c, lw=2, label=l) for c, l in (('#ffb000', 'Velum'), ('#ff7eb6', 'Rear pharyngeal wall'), ('#7fd4ff', 'Tongue surface'))] + [plt.Line2D([], [], color='#888888', lw=1.2, ls=(0, (2, 2)), label='Inferred, not seen'), plt.Line2D([], [], marker='o', ls='', mfc='white', mec='black', ms=5, label='Velum edge marked before tracing')]
fig.legend(handles=h, loc='lower center', ncol=5, frameon=False, fontsize=10); fig.subplots_adjust(.035, .05, .995, .965, .03, .03); fig.savefig(sys.argv[1], dpi=150)
