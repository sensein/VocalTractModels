"""Every version of the two sentences as its own labeled sound file, with scores against the film's sound, and one picture of the spectrograms. The files hold or imitate the film's sound and stay out of the repository.
sentence_versions.py run | write FOLDER"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); MODE = sys.argv[1:]; sys.argv = sys.argv[:1] + ['none']
from film.say import *; import soundfile as sf
OLD = f'{DATA}/versions_old.pkl'
def one(a):
    k, i = a
    if k.startswith('fit '): return pickle.load(open(f'{DATA}/fitsound_{k[4:]}_{i}.pkl', 'rb'))['y']
    if k == 'rigid': A, L = rigid(i)
    else: A, L = pickle.load(open(f'{DATA}/tongue_sound/{i}_{k}.pkl', 'rb'))['q']['shape']
    return say(i, A, L)[0]
NEW = {'New sound, new tongue fitted to the picture and the sound': 'fit v3', 'New sound, new tongue fitted to the sound alone': 'fit sound', 'New sound, new tongue fitted to the picture alone': 'fit picown', 'New sound, new tongue fitted to the picture alone, one command per sound': 'commands fit', 'New sound, target regions from single words': 'regions', 'New sound, earlier rigid tongue': 'rigid'}
if __name__ == '__main__' and MODE[0] == 'run':
    from multiprocessing import get_context
    J = [(k, i) for k in NEW.values() for i in (0, 1)]
    with get_context('spawn').Pool(4) as p: R = p.map(one, J, chunksize=1)
    O = pickle.load(open(OLD, 'rb')); V = {'Film': [sent(0), sent(1)], 'Film rebuilt from pulses, noise, and a filter': O['film, filtered pulses and noise (ceiling)']}; V.update({n: R[2 * j:2 * j + 2] for j, n in enumerate(NEW)}); V.update({'What you heard, new tongue fitted to the picture': O['new tongue, fitted to the film'], 'What you heard, target regions from single words': O['new tongue, regions']}); pickle.dump(V, open(f'{DATA}/versions_new.pkl', 'wb'))
    with get_context('spawn').Pool(4) as p: sc = dict(zip(list(V)[1:], p.map(score, list(V.values())[1:], chunksize=1)))
    for k, s in sc.items(): print(k, s)
    json.dump({k.replace('What you heard', 'Earlier sound'): s for k, s in sc.items()}, open('results/sentence_sound.json', 'w'), indent=1)
elif __name__ == '__main__':
    F_ = pathlib.Path(MODE[1]); F_.mkdir(exist_ok=True, parents=True); V = pickle.load(open(f'{DATA}/versions_new.pkl', 'rb')); lev = lambda s: s / np.sqrt((s ** 2).mean()) * .07; gap = np.zeros(int(.6 * FS)); J = lambda S: np.concatenate([lev(S[0]), gap, lev(S[1])])
    for n, (k, S) in enumerate(V.items()): y = J(S); print(k, round(float(abs(y).max()), 2)); sf.write(F_ / f'{n + 1} {k}.wav', np.clip(y, -.99, .99), FS)
    a, b, c = 'Film', 'New sound, new tongue fitted to the picture alone', 'New sound, new tongue fitted to the picture and the sound'; sf.write(F_ / 'Compare, film then picture alone then picture and sound, each sentence.wav', np.clip(np.concatenate([np.r_[lev(V[k][i]), gap] for i in (0, 1) for k in (a, b, c)]), -.99, .99), FS)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; fig, ax = plt.subplots(3, 2, figsize=(19, 9.5), sharex='col', sharey=True)
    for i in (0, 1):
        for r, (k, nm) in enumerate(((a, 'Film'), (b, 'Model, tongue fitted to the picture alone'), (c, 'Model, tongue fitted to the picture and the sound'))):
            s = V[k][i]; f, t, P = signal.stft(np.r_[s[0], s[1:] - .9 * s[:-1]], FS, nperseg=128, noverlap=96, nfft=512, boundary=None); D = 20 * np.log10(abs(P) + 1e-9); m = np.percentile(D, 99.8); x = ax[r, i]; x.imshow(D[f < 5500], origin='lower', aspect='auto', extent=[t[0], t[-1], 0, 5.5], cmap='gray_r', vmin=m - 52, vmax=m); x.set_title(f'{nm}, sentence {i + 1}', loc='left', fontsize=13); x.set_ylabel('kHz') if i == 0 else 0; x.set_xlabel('s') if r == 2 else 0
            for p, u, v in SEG[i]: x.axvline(u - Q_[i]['t0'], color='#2a78d6', lw=.4); x.text((u + v) / 2 - Q_[i]['t0'], 5.05, p.replace('+', ''), color='#2a78d6', ha='center', fontsize=10) if r == 0 and not (p.endswith('+') and v - u < .04) else 0
    plt.tight_layout(); plt.savefig(F_ / 'Spectrograms, film and two versions.png', dpi=75)
