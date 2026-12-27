"""What the controller learns from the film: one target per sound, from the 30 single words and the two sentences (each token's middle; two parts for the diphthongs).

Auditory: F1 to F3 measured in the film's sound. Somatosensory: degree and place of the narrowest point in front, at the body, and in the throat, from the traced tongue; lip opening and protrusion; larynx height.
Each comes with its spread over tokens. learn(leave) keeps the named utterances out ('s0', 's1' for the sentences). Consonants made with the tongue have no lip target of their own weight (small weight)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.regions import *; from film.voice_fit import sentences; from film.sentences import SEG as SEG_
PARTS = {'aɪ': (('aɪ1', .1, .4), ('aɪ2', .75, .98)), 'oʊ': (('oʊ1', .1, .4), ('oʊ2', .65, .95))}; TWO = {'aɪ1', 'aɪ2', 'oʊ1', 'oʊ2'}
def gather():
    """One row per token: utterance, sound, formants (log, NaN where none), places and degrees, lips, larynx height, duration."""
    f = pathlib.Path(f'{DATA}/token_targets.pkl')
    if f.exists(): return pickle.load(open(f, 'rb'))
    S = sentences(); U = [(f'i{n}', c['seg'], l, c['t0'] + np.arange(c['n']) * DT, np.asarray(c['F'])[:c['n']], np.asarray(c['wF'])[:c['n']]) for n, (c, l) in enumerate(lagged())] + [(f's{i}', SEG_[i], LAGS[i], q['t0'] + np.arange(len(q['x'])) * .005, np.log(q['Ft']), q['wF']) for i, q in enumerate(S)]; s1 = jax.jit(jax.vmap(senses)); R = []
    for u, seg, lag, t, F, w in U:
        for p, a, b in seg:
            if p.endswith('+'): continue
            for nm, x, y in PARTS.get(p, ((p, .35, .8),)):
                t_ = np.linspace(a + x * (b - a), a + y * (b - a), 5); k = np.clip(np.unique(np.round((t_ - lag) * FPS).astype(int) - 48), 0, len(LINE) - 1); e, h = extras((k + 48) / FPS + lag, lag); v = np.median(np.array(s1(f4(cm(LINE[k])[:, :40]), f4(AF.YF[k, 0]), f4(e), f4(h))), 0)[3:9]; i = (t >= a + x * (b - a)) & (t <= a + y * (b - a)) & (w > 0); R.append(dict(u=u, p=nm, F=np.median(F[i], 0) if i.any() else np.full(3, np.nan), som=v, lips=np.median(e, 0), lh=float(np.median(h)), dur=b - a))
    pickle.dump(R, open(f, 'wb')); return R
RULED = {'h': None, 'w': np.log([380., 750., 2300.])}          # /w/: the film gives only its end (505, 825 Hz) and the lips; the rest from its usual values. The third formant read in "yellow" jumps by 1 kHz inside the vowel, so a usual value takes its place in /oʊ/
def learn(leave=()):
    R = gather(); T = {}; kept = {}
    for p in sorted(set(r['p'] for r in R)):
        rs = [r for r in R if r['p'] == p and r['u'] not in leave]
        if not rs: rs = [r for r in R if r['p'] == p]; kept[p] = 'only in the left-out sentence'
        w = np.array([min(r['dur'], .6) for r in rs]); F = np.array([r['F'] for r in rs]); ok = ~np.isnan(F[:, 0]); m = lambda k: np.average([r[k] for r in rs], axis=0, weights=w); T[p] = dict(F=np.average(F[ok], axis=0, weights=w[ok]) if ok.any() else None, som=m('som'), sd=np.std([r['som'] for r in rs], 0), lips=m('lips'), lh=float(m('lh')), n=len(rs))
    T['w']['F'] = RULED['w']; T['oʊ1']['F'] = np.r_[T['oʊ1']['F'][:2], np.log(2350.)]; return T, kept
if __name__ == '__main__':
    T, _ = learn()
    for p, t in T.items(): print(p, t['n'], None if t['F'] is None else np.exp(t['F']).round().astype(int).tolist(), t['som'].round(2).tolist(), 'lips', t['lips'].round(2).tolist(), 'larynx', round(t['lh'], 2))
