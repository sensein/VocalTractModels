"""Summary figure of the film results."""
import sys, pathlib, json, pickle; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.alpha': .25, 'font.family': 'DejaVu Sans'}); B, O, G = '#2a6fbb', '#d9652b', '#555555'
fig, ax = plt.subplots(2, 3, figsize=(12.5, 7)); C = json.load(open('results/coarticulation.json'))
st = pickle.load(open(f'{DATA}/fit_film.pkl', 'rb')); q = st["hə'tɑ"]; t = np.arange(q['vend'] + 20) * .005; n = len(t)
for a, (j, nm) in zip(ax[0, :2], ((0, 'Jaw opening'), (1, 'Tongue body, front-back'))):
    a.plot(t, q['film'][:n, j], color=G, lw=2.5, alpha=.6, label='Film'); a.plot(t, q['x'][:n, j], color=B, lw=1.6, label='Model, feedforward only'); a.set(title=nm + ", item hə'tɑ", xlabel='Time (s)', ylabel='cm'); a.legend(frameon=False)
a = ax[0, 2]; v = q['wF'][:n] > .5
for j in (0, 1): a.plot(np.where(v, t, np.nan), np.where(v, q['Ft'][:n, j], np.nan), color=G, lw=2.5, alpha=.6, label='Sound track' if j == 0 else None); a.plot(np.where(v, t, np.nan), np.where(v, q['F'][:n, j], np.nan), color=B, lw=1.6, label='Model' if j == 0 else None)
a.set(title="F1 and F2, item hə'tɑ", xlabel='Time (s)', ylabel='Hz'); a.legend(frameon=False)
a = ax[1, 0]; ev = ['sch', 'clo', 'mid', 'rel']; nm = dict(jaw='Jaw', body_x='Tongue body, front-back', lip_gap='Lip opening')
for (k, l), c, m in zip(nm.items(), (O, B, G), 'osD'): r = C['slopes'][k]; a.errorbar(np.arange(4), [r[e][0] for e in ev], [1.96 * r[e][1] for e in ev], color=c, marker=m, capsize=3, label=l)
a.set_xticks(range(4), ['Schwa', 'Closure\nonset', 'Mid\nclosure', 'Release']); a.axhline(0, color='k', lw=.6); a.set(title='Dependence on the coming vowel, /t/ items', ylabel='Slope on vowel position'); a.legend(frameon=False)
a = ax[1, 1]; F, Au = [json.load(open(f'results/film_fit_{m}.json')) for m in ('film', 'audio')]; med = lambda R: np.median([r['rms_ff'] for r in R], 0); lab = ['Jaw', 'Tongue\nfront-back', 'Tongue\nheight', 'Upper\nlip', 'Lower\nlip', 'Larynx']; x = np.arange(6)
a.bar(x - .2, med(F), .38, color=B, label='Taught posture and sound'); a.bar(x + .2, med(Au), .38, color=O, label='Taught sound only'); a.set_xticks(x, lab, fontsize=7.5); a.set(title='Distance from the film (median over items)', ylabel='rms (cm)', ylim=(0, .52)); a.legend(frameon=False, loc='upper right')
a = ax[1, 2]; P = json.load(open('results/perturb_E12.json'))['E1']; tt = (np.arange(240) - 60) * 5
for k, c in (('DIVA', B), ('SFC', O), ('TD', G)): a.plot(tt, np.array(P[k]['curve']) / .25 * 100, color=c, label={'DIVA': 'DIVA', 'SFC': 'State feedback', 'TD': 'Task dynamics'}[k])
a.set(title='Response to an unexpected F1 shift', xlabel='Time after shift onset (ms)', ylabel='Compensation (% of shift)', xlim=(-100, 850)); a.legend(frameon=False)
plt.tight_layout(); plt.savefig(sys.argv[1], dpi=150)
