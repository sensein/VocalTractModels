"""Rear of the tongue before and after the retracing, on the combined frames, with the points marked by an AI system. figure_rear.py OUT.png OLD.pkl"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from film import outline as O; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); OLD = pickle.load(open(sys.argv[2], 'rb'))['parts']; M = json.load(open(pathlib.Path(__file__).parent / 'marks/rear_tongue.json')); E = json.load(open('results/rear_tongue.json'))['frames']
SHOW = [(1171, '/i/ in "hi\'di"'), (1249, '/g/ in "hi\'gi"'), (958, '/u/ in "hə\'tu"'), (1621, '/k/ in sentence 2'), (675, '/ɑ/ in "hɑp"'), (1303, '/ɑ/ in "hi\'gɑ"')]; B = (84, 84, 212, 262); C = {'Tongue surface': '#ffb000', 'Epiglottis': '#ff7eb6', 'Rear pharyngeal wall': '#7fd4ff'}
plt.rcParams['font.family'] = 'DejaVu Sans'; fig, ax = plt.subplots(3, 6, figsize=(12.5, 9.4))
for j, (q, t) in enumerate(SHOW):
    k = q - 48; r = cv2.GaussianBlur(np.array(S[k]), (0, 0), .9); r = r - cv2.GaussianBlur(r, (0, 0), 18); im = np.clip(.46 + r / .15, 0, 1); m = M[str(q)]; e = E[str(q)]
    for i in range(3):
        a = ax[i, j]; a.imshow(im, cmap='gray', vmin=0, vmax=1, interpolation='bicubic'); a.set(xlim=(B[0], B[2]), ylim=(B[3], B[1]), xticks=[], yticks=[]); [s.set_visible(False) for s in a.spines.values()]
        if i:
            for n, P, seen in (OLD[k] if i == 1 else O.parts(k)):
                c = C.get(n)
                if c: seen = np.broadcast_to(np.asarray(seen, bool), (len(P),)) if np.ndim(seen) else np.full(len(P), bool(seen)); a.plot(*np.where(seen[:, None], P, np.nan).T, color=c, lw=1.8); a.plot(*P.T, color=c, lw=1.1, ls=(0, (2, 2)))
            a.plot(*np.array(m['tongue']).T, 'o', ms=3.6, mfc='white', mec='black', mew=.7); a.plot(*np.array(m['epiglottis']).T, 's', ms=3.4, mfc='#444444', mec='white', mew=.7) if m['epiglottis'] else 0
            a.text(.97, .03, f"{e['root_' + ('old', 'new')[i - 1]]:.1f} mm", transform=a.transAxes, color='white', ha='right', fontsize=9.5)
    ax[0, j].set_title(t, fontsize=9.5)
for i, t in enumerate(('Picture', 'Earlier trace', 'New trace')): ax[i, 0].set_ylabel(t, fontsize=11)
ax[0, 0].plot([180, 208], [256, 256], color='white', lw=2.5); ax[0, 0].text(194, 252, '1 cm', color='white', ha='center', fontsize=8.5)
h = [plt.Line2D([], [], color=c, lw=2, label=l) for l, c in C.items()] + [plt.Line2D([], [], color='#888888', lw=1.2, ls=(0, (2, 2)), label='Inferred, not seen'), plt.Line2D([], [], marker='o', ls='', mfc='white', mec='black', ms=5, label='Tongue marks'), plt.Line2D([], [], marker='s', ls='', mfc='#444444', mec='#999999', ms=5, label='Epiglottis marks')]
fig.legend(handles=h, loc='lower center', ncol=6, frameon=False, fontsize=9.5); fig.text(.995, .984, 'Numbers: median distance of the tongue root from the marks, with the frame left out of the tuning', ha='right', fontsize=8.5, color='#444444'); fig.subplots_adjust(.035, .05, .995, .945, .03, .03); fig.savefig(sys.argv[1], dpi=150)
