"""Muscle activations fitted to the film. figure_muscles.py OUT.png"""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from vt.muscles import MUS, SH
B, O, G = '#2a6ebb', '#d8642a', '#999999'; plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.alpha': .25})
D = pickle.load(open(f'{DATA}/muscles.pkl', 'rb')); R = json.load(open('results/muscles.json')); S = json.load(open('results/muscle_steps.json')); fig = plt.figure(figsize=(13, 7.4)); gs = fig.add_gridspec(4, 5, hspace=1.5, wspace=.9)
a = fig.add_subplot(gs[:, :3]); d, A = D['sent'][0], D['As'][0]; T = d['end']; t = np.arange(T) * .005; a.grid(False)
for i in range(10): y = 9 - i; a.fill_between(t, y, y + np.clip(A[:T, i], 0, 1) * .92, color=B if i < 8 else O, lw=0); a.axhline(y, color='#cccccc', lw=.6, zorder=0)
a.set_yticks(np.arange(10) + .3, MUS[::-1]); a.set_xlabel('Time (s)'); a.set_xlim(0, t[-1]); a.set_ylim(-.1, 10.5); a.set_title('Activations in sentence 1 (full height = 100%)')
[a.text((x + y) / 2 * .005, 10.05, p, ha='center', fontsize=8, color='#555555') for p, x, y in d['seg'] if not p.endswith('+')]
b = fig.add_subplot(gs[:2, 3:]); V = R['vowels']; x = np.arange(4); w = .2; vs = [('i', B, 'i'), ('u', '#7fb0dd', 'u'), ('æ', '#f0b48f', 'æ'), ('ɑ', O, 'ɑ')]
for j, (v, c, l) in enumerate(vs): b.bar(x + (j - 1.5) * w, [100 * V[v][k] for k in range(4)], w * .9, color=c, label=l)
b.set_xticks(x, ['Genioglossus,\nposterior', 'Genioglossus,\nanterior', 'Styloglossus', 'Hyoglossus'], fontsize=8.5); b.set_ylabel('Activation (%)'); b.set_title('Tongue muscles in vowels'); b.legend(frameon=False, ncol=4, fontsize=9, loc='upper left'); b.grid(axis='x', visible=False)
c = fig.add_subplot(gs[2:, 3:]); x = np.arange(5); c.bar(x - .2, 10 * np.array(S['positions']['rms']), .38, color=G, label='Position commands'); c.bar(x + .2, 10 * np.array(S['muscles']['rms']), .38, color=B, label='Muscle activations'); c.set_xticks(x, ['Jaw', 'Tongue\nfront-back', 'Tongue\nheight', 'Tip\nfront-back', 'Tip\nheight'], fontsize=8.5); c.set_ylabel('Distance from film (mm)'); c.set_title('One constant command per phoneme'); c.legend(frameon=False, fontsize=9, loc='upper left'); c.set_ylim(0, .98); c.grid(axis='x', visible=False)
fig.savefig(sys.argv[1], dpi=130, bbox_inches='tight')
