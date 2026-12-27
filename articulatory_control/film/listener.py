"""A simple automatic listener made from the film's own sounds: each sound is three states with the mean mel cepstra (and their changes) of its tokens in the words and sentences, one spread for all.
It finds the word sequence from a vocabulary that fits best (words may follow each other in any order). It knows the speaker and the vocabulary, but not the sentence. It says whether the sounds can be told apart by their
spectra, not whether a person understands them."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.compare_sound import *; from film.sentences import SEG; from scipy.fft import dct
def feats_(s):
    """Cepstra of each 5 ms, loud parts normalized, with changes over 30 ms. Limited to the film's band."""
    M = mel(s); M = np.maximum(M, np.percentile(M, 99) - 45); e = M.mean(0); k = e > np.percentile(e, 95) - 22; M = M - M[:, k].mean(1, keepdims=True); c = dct(M, axis=0, norm='ortho')[:14]; c[0] *= .4; d = np.stack([np.interp(np.arange(c.shape[1]) + 3, np.arange(c.shape[1]), v) - np.interp(np.arange(c.shape[1]) - 3, np.arange(c.shape[1]), v) for v in c]); return np.r_[c, 1.2 * d].T
def tokens_():
    """All tokens of all sounds with their features, from the items (one stretch of sound each) and the sentences."""
    from film.shared_tongue import lagged; U = [c['seg'] for c, _ in lagged()] + [SEG[0], SEG[1]]; o = []
    for u, seg in enumerate(U):
        t0 = seg[0][1] - .25; X = feats_(ref(t0, int((seg[-1][2] - t0 + .25) * FS))); f = lambda t: int(round((t - t0 - .01) / .005))
        o += [(u, p, X[f(a):max(f(b), f(a) + 3)]) for p, a, b in seg]; o += [(u, '#', X[:f(seg[0][1]) - 6]), (u, '#', X[f(seg[-1][2]) + 6:])]
    return o
def models(leave=()):
    D = {}; tk = [t for t in tokens_() if t[0] not in leave] ; al = {t[1] for t in tk}
    for u, p, X in tk + [t for t in tokens_() if t[1] not in al]: D.setdefault(p, []).append([x.mean(0) for x in np.array_split(X, 3) if len(x)] if p != 'aɪ' and p != 'oʊ' else [x.mean(0) for x in np.array_split(X, 3)])
    M = {p: np.mean([d for d in v if len(d) == 3], 0) for p, v in D.items()}; R = np.concatenate([np.array(d) - M[p] for p, v in D.items() for d in v if len(d) == 3]); W = np.concatenate([X - np.repeat(np.array([x.mean(0) for x in np.array_split(X, 3)]), [len(x) for x in np.array_split(X, 3)], 0) for u, p, X in tk if len(X) >= 3]); sd = np.sqrt((R ** 2).mean(0) + (W ** 2).mean(0)); M['h'] = np.stack([M['k+'][2]] * 3); return M, sd
def expand(ph, M):
    o = []
    for k, p in enumerate(ph):
        o.append(p)
        if p + '+' in M and (k + 1 == len(ph) or ph[k + 1] in VOWEL_ | {'l', 'w', 'j'}): o.append(p + '+')
    return o
VOWEL_ = set('ɑ æ ʌ ə ɛ ɪ i ʊ u ɔ ɚ aɪ oʊ'.split())
def decode(y, vocab, M, sd, pen=18., stay=.5, order=None):
    """Best word sequence. vocab: word -> sounds. order: optional list of allowed word sets, one per place (then exactly these places are filled)."""
    X = feats_(y); T = len(X); S = []; names = []
    for w, ph in vocab.items():
        for n, p in enumerate(expand(ph, M)):
            for j in range(3): S.append(M[p][j]); names.append((w, n == 0 and j == 0, False, p, j))
        names[-1] = (*names[-1][:2], True, *names[-1][3:])
    for j in range(3): S.append(M['#'][j]); names.append(('#', j == 0, j == 2, '#', j))
    S = np.array(S); N = len(S); E = .5 * (((X[:, None] - S[None]) / sd) ** 2).sum(2) / 4.; first = np.array([n[1] for n in names]); last = np.array([n[2] for n in names]); G = np.full(N, 1e9); G[first] = E[0][first]; B = np.zeros((T, N), int); opt = np.array([n[3].endswith('+') and n[4] == 0 for n in names])
    for t in range(1, T):
        en = np.where(last, G, 1e9); e = int(en.argmin()); c = np.stack([G + stay, np.r_[1e9, G[:-1]], np.r_[1e9, 1e9, G[:-2]] + 1.5, np.full(N, en[e] + pen)]); c[1][first] = 1e9; c[2][first] = 1e9; k2 = np.roll(first, 1); c[2][k2] = 1e9; c[3][~first] = 1e9; k = c.argmin(0); G = c[k, np.arange(N)] + E[t]; B[t] = np.where(k == 0, np.arange(N), np.where(k == 1, np.arange(N) - 1, np.where(k == 2, np.arange(N) - 2, e)))
    s = int(np.where(last, G, 1e9).argmin()); path = [s]
    for t in range(T - 1, 0, -1): s = B[t, s]; path.append(s)
    path = path[::-1]; o = [names[path[0]][0]] + [names[b][0] for a, b in zip(path[:-1], path[1:]) if first[b] and a != b and (last[a])]; return [w for w in o if w != '#'], float(G.min())
def errors(ref_, hyp):
    """Word errors: substitutions, deletions, insertions."""
    D = np.zeros((len(ref_) + 1, len(hyp) + 1), int); D[:, 0] = np.arange(len(ref_) + 1); D[0] = np.arange(len(hyp) + 1)
    for i in range(len(ref_)):
        for j in range(len(hyp)): D[i + 1, j + 1] = min(D[i, j] + (ref_[i] != hyp[j]), D[i, j + 1] + 1, D[i + 1, j] + 1)
    return int(D[-1, -1])
