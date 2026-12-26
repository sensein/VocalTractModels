"""Summary figure: sentences, voice control, velum, transfer from the items, and recovery of a talker's parameters."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.compare_sound import *; from film.voice_fit import sentences; from film.sentences import SEG; from film.velum_fit import port_area; from people.talker import FIT; import people.recover as rec
from multiprocessing import get_context
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.alpha': .25, 'font.family': 'DejaVu Sans'}); B, O, G = '#2a6fbb', '#d9652b', '#555555'
def main(out):
    fig, ax = plt.subplots(2, 3, figsize=(13.5, 7.2)); q = sentences()[0]; T = cut(q); t = np.arange(T) * .005; R = [r for r in pickle.load(open(f'{DATA}/sound_0.pkl', 'rb')) if r['name'] == 'sentence 1'][0]; seg = [(p, a - q['t0'], b - q['t0']) for p, a, b in SEG[0]]
    def phones(a, y):
        for p, s, e in seg:
            if p[0] in 'ɛɑiɪɔaou': a.text((s + e) / 2, y, p, fontsize=7, ha='center', color=G)
    a = ax[0, 0]; a.plot(t, q['film'][:T, 1], color=G, lw=2.5, alpha=.6, label='Film'); a.plot(t, q['x'][:T, 1], color=B, lw=1.6, label='Model'); a.set(title='Tongue body, front-back, sentence 1', ylabel='cm', ylim=(-1.6, 1.1), xlim=(0, 4.2)); phones(a, 1.0); a.legend(frameon=False, loc='lower right', ncol=2)
    a = ax[0, 1]; f0 = f0s(q, T); tt, f, v = f0_track(R['y'], FS, .05, T * .005 - .05); vo = (q['av'][:T] > 0) & (np.arange(T) < q['vend']); a.plot(t, np.where(vo, f0, np.nan), color=G, lw=2.5, alpha=.6, label='Film'); a.plot(tt, np.where((v > .75) & np.interp(tt, t, vo).astype(bool), f, np.nan), color=B, lw=1.6, label='Vocal fold model'); a.set(title='F0, sentence 1', ylabel='Hz', xlim=(0, 4.2)); a.legend(frameon=False)
    a = ax[0, 2]; a.plot(t, R['ps'], color=B, label='Lung pressure (cm H2O)'); a.plot(t, R['ct'] * 20, color=O, label='Cricothyroid activation (x20)'); a.set(title='Control signals behind F0 and loudness', ylim=(0, 15), xlim=(0, 4.2)); a.legend(frameon=False)
    a = ax[1, 0]; q2 = sentences()[1]; T2 = cut(q2); t2 = np.arange(T2) * .005; a.plot(t2, port_area(q2['t0'] + t2, q2['lag']), color=B)
    for p, s, e in SEG[1]:
        if p == 'n': a.axvspan(s - q2['t0'], e - q2['t0'], color=O, alpha=.25, lw=0)
    a.set(title='Velar opening traced in sentence 2, /n/ shaded', ylabel='cm$^2$ (assumed scale)', xlabel='Time (s)', xlim=(.1, 3.5), ylim=(-.02, .8))
    a = ax[1, 1]; D = json.load(open('results/transfer.json')); lab = ['jaw', 'tongue x', 'tongue y', 'lip gap']; x = np.arange(4); a.bar(x - .2, [D[f'vowels {k}']['r'] for k in lab], .38, color=B, label='Vowels'); a.bar(x + .2, [D[f'consonants {k}']['r'] for k in lab], .38, color=O, label='Consonants'); a.set_xticks(x, ['Jaw', 'Tongue\nfront-back', 'Tongue\nheight', 'Lip\nopening']); a.set(title='Item postures against the same\nphonemes in the sentences', ylabel='Correlation', ylim=(0, 1.1)); a.legend(frameon=False, ncol=2, loc='upper left')
    with get_context('spawn').Pool(4) as p: X = p.map(rec.one, [(i, 1) for i in range(60)])
    a = ax[1, 2]; tr = np.array([k['true'] for k in X]); y = np.array([k['both'] for k in X]); lo, hi = rec.TR.T
    for j, (c, m, l) in enumerate(((B, 'o', 'Auditory gain'), (O, 's', 'Somatosensory gain'), (G, '^', 'Auditory delay'), ('#7a5ca8', 'D', 'Learning rate'))): a.plot((tr[:, j] - lo[j]) / (hi - lo)[j], (y[:, j] - lo[j]) / (hi - lo)[j], m, color=c, ms=3.5, alpha=.75, label=f"{l}, r = {np.corrcoef(tr[:, j], y[:, j])[0, 1]:.2f}")
    a.plot([0, 1], [0, 1], color='k', lw=.7); a.set(title='Recovered from one simulated session', xlabel='True value (share of range)', ylabel='Recovered value', ylim=(-.3, 1.9)); a.legend(frameon=False, fontsize=7.5, loc='upper left')
    plt.tight_layout(); plt.savefig(out, dpi=140)
if __name__ == '__main__': main(sys.argv[1])
