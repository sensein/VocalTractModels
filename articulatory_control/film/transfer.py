"""Do phoneme postures measured in the items predict connected speech? Item postures (vowel middle, consonant closure) against the
same phonemes in the two sentences, then whole paths made from item postures only and passed through the articulator dynamics."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.sentences import *; from film.fit_sentences import LAGS
CH = {'jaw': FX[:, 0], 'tongue x': FX[:, 1], 'tongue y': FX[:, 2], 'lip gap': gap}; X = np.stack(list(CH.values()), 1); t = FT['t']; W = np.array([OMEGA[0], OMEGA[1], OMEGA[2], OMEGA[6]])
at = lambda a, b: X[(t >= a) & (t <= b)].mean(0) if ((t >= a) & (t <= b)).any() else X[np.argmin(abs(t - .5 * (a + b)))]
def targets():
    T = {}
    for e, l in zip(EV, LAG_S):
        n = e['item'].replace("'", ''); on, off = e['v_on'] * .001 - l, e['v_off'] * .001 - l; v = n[2] if n[1] == 'ə' else None; cvc = n[1] != 'ə' and len(n) == 3
        vow = n[3] if n[1] == 'ə' else (n[1] if cvc else None)
        if vow: T.setdefault(vow, []).append(at(on + .35 * (off - on), on + .65 * (off - on)))
        if n[1] == 'ə' and 'schwa' in e: a, b = [q * .001 - l for q in e['schwa']]; T.setdefault('ə', []).append(at(a, b))
        if n[1] == 'ə' and e.get('clo') is not None: b = (e['burst'] if e.get('burst') else e['v_on'] - 20) * .001 - l; T.setdefault(n[2], []).append(at(e['clo'] * .001 - l + .03, b))
        if n == 'hənɛ': T.setdefault('n', []).append(at(13.15 - l, 13.30 - l))
        if n == 'həzɛ': T.setdefault('z', []).append(at(15.87 - l, 15.97 - l))
    return {k: np.mean(v, 0) for k, v in T.items()}, {k: len(v) for k, v in T.items()}
if __name__ == '__main__':
    T, N = targets(); T['g'], T['b'] = T['k'], T['p']; print({k: (N.get(k, 0), v.round(2).tolist()) for k, v in T.items()}); P, Q, nm, D = [], [], [], []; R = {}
    for i in (0, 1):
        for p, a, b in SEG[i]:
            if p in T: P.append(T[p]); Q.append(at(a + .3 * (b - a) - LAGS[i], b - .3 * (b - a) - LAGS[i])); nm.append(p); D.append(b - a)
    P, Q, nm, D = np.array(P), np.array(Q), np.array(nm), np.array(D); vw = np.isin(nm, list('ɛɑiɪæʊuə'))
    for lab, k in (('vowels', vw), ('consonants', ~vw)):
        for j, c in enumerate(CH): s = np.polyfit(P[k, j], Q[k, j], 1); e = Q[k, j] - P[k, j]; R[f'{lab} {c}'] = dict(n=int(k.sum()), r=float(np.corrcoef(P[k, j], Q[k, j])[0, 1]), slope=float(s[0]), rms=float((e ** 2).mean() ** .5), rms_mean=float(Q[k, j].std())); print(lab, c, {a: round(b, 2) for a, b in R[f'{lab} {c}'].items()})
    # whole paths: only item postures; phones absent from the items are passed over
    for i in (0, 1):
        a0, b0 = SEG[i][0][1], SEG[i][-1][2]; g = np.arange(a0, b0, DT); film = np.stack([np.interp(g - LAGS[i], t, X[:, j]) for j in range(4)], 1); known = np.zeros(len(g), bool); U = np.full((len(g), 4), np.nan)
        for p, a, b in SEG[i]:
            if p in T: k = (g >= a) & (g < b); U[k] = T[p]; known |= k
        ok = np.isfinite(U[:, 0]); U = np.stack([np.interp(g, g[ok], U[ok, j]) for j in range(4)], 1); best = {}
        for lead in (0, 6, 12, 18):
            u = np.r_[U[lead:], np.repeat(U[-1:], lead, 0)] if lead else U; x, v = film[0].copy(), np.zeros(4); Y = []
            for q in u: e = x - q; k = v + W * e; ex = np.exp(-W * DT); x, v = q + (e + k * DT) * ex, (v - W * k * DT) * ex; Y.append(x)
            Y = np.array(Y); best[lead] = [float(np.corrcoef(Y[:, j], film[:, j])[0, 1]) for j in range(4)]; er = [float(((Y - film)[:, j] ** 2).mean() ** .5) for j in range(4)]; print('sentence', i + 1, 'command lead %d ms' % (lead * 5), 'r', np.round(best[lead], 2), 'rms', np.round(er, 2), 'sd', film.std(0).round(2), 'share of time with item phones %.2f' % known.mean()); R[f'sentence {i + 1} lead {lead * 5}'] = dict(r=best[lead], rms=er, sd=film.std(0).tolist(), known=float(known.mean()))
    json.dump(R, open('results/transfer.json', 'w'), indent=0)
