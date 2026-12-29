"""Targets for the two sentences: segments read from the sound track (s), formant tracks, F0, and traced postures.

phone, start, end; stops are split into closure (e.g. 'k') and release noise ('k+')."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.fit_controller import *
from scipy import signal
S1 = """w 47.055 47.150|aɪ 47.150 47.350|d 47.350 47.405|ɪ 47.405 47.540|d 47.540 47.580|k 47.580 47.635|k+ 47.635 47.695|ɛ 47.695 47.890|n 47.890 48.055|s 48.055 48.215|ɛ 48.215 48.335|t 48.335 48.500|ð 48.500 48.520|ə 48.520 48.565|s 48.565 48.720|ɑ 48.720 48.905|g 48.905 48.980|i 48.980 49.100|n 49.100 49.235|ɛ 49.235 49.400|t 49.400 49.470|t+ 49.470 49.530|ə 49.530 49.660|ɔ 49.660 49.795|n 49.795 49.865|t 49.865 49.915|t+ 49.915 49.950|ɑ 49.950 50.090|p 50.090 50.180|ə 50.180 50.270|v 50.270 50.345|ɪ 50.345 50.460|z 50.460 50.535|d 50.535 50.625|d+ 50.625 50.645|ɛ 50.645 50.805|k 50.805 50.960|k+ 50.960 51.060"""
S2 = """aɪ 52.150 52.330|æ 52.330 52.405|v 52.405 52.475|p 52.475 52.530|p+ 52.530 52.585|ʊ 52.585 52.670|t 52.670 52.720|b 52.720 52.855|l 52.855 52.920|ʌ 52.920 53.095|d 53.095 53.135|ɔ 53.135 53.280|n 53.280 53.355|ɚ 53.355 53.580|t 53.580 53.680|t+ 53.680 53.765|u 53.765 53.940|k 53.940 54.030|k+ 54.030 54.095|l 54.095 54.125|i 54.125 54.245|n 54.245 54.425|j 54.425 54.480|ɛ 54.480 54.600|l 54.600 54.665|oʊ 54.665 54.860|ʃ 54.860 55.045|u 55.045 55.420|z 55.420 55.620"""
SEG0 = [[(p, float(a), float(b)) for p, a, b in (q.split() for q in S.split('|'))] for S in (S1, S2)]      # first reading
SEG = [[(p, a, b) for s, p, a, b, _ in json.load(open('results/sentence_segments.json')) if s == n] for n in (1, 2)] if pathlib.Path('results/sentence_segments.json').exists() else SEG0      # moved to the marked events, film/mark_events.py
PL = dict(p=0, b=0, t=1, d=1, n=1, s=1, z=1, k=2, g=2); PL['ʃ'] = 1
def f0_track(y, fs, a, b, hop=.005):
    """F0 by normalized autocorrelation with a Viterbi pass over lag (no octave jumps)."""
    s = signal.sosfiltfilt(signal.butter(2, [60, 900], 'band', fs=fs, output='sos'), y); t = np.arange(a, b, hop); L = np.arange(int(fs / 190), int(fs / 65)); w = int(.030 * fs); C = np.zeros((len(t), len(L)))
    for i, q in enumerate(t):
        c = int(q * fs); x = s[c - w // 2:c - w // 2 + w + L[-1]]; m = np.lib.stride_tricks.sliding_window_view(x[L[0]:], w)[:len(L)]; C[i] = m @ x[:w] / np.sqrt((x[:w] @ x[:w]) * (m ** 2).sum(1) + 1e-10)
    v = C.max(1); lf = np.log(fs / L); D = np.zeros_like(C); B = np.zeros(C.shape, int); D[0] = C[0]; pen = 900 * (lf[:, None] - lf[None]) ** 2; pen = np.minimum(pen, 1.5)
    for i in range(1, len(t)):
        g = max(v[i], 0) ** 2; q = D[i - 1][None] - pen * (.3 + g); B[i] = q.argmax(1); D[i] = C[i] * g + .06 * lf * g + q[np.arange(len(L)), B[i]]
    p = np.zeros(len(t), int); p[-1] = D[-1].argmax()
    for i in range(len(t) - 1, 0, -1): p[i - 1] = B[i, p[i]]
    f = fs / L[p]; ok = v > .6; f = np.interp(t, t[ok], f[ok]); k = np.hanning(9); k /= k.sum(); return t, np.convolve(np.pad(f, 4, mode='edge'), k, 'valid'), v
def sent_spec(si, lag, use_posture=True):
    seg = SEG[si]; t0 = seg[0][1] - .12; T = int(round((seg[-1][2] + .15 - t0) / DT)); t = t0 + np.arange(T) * DT; J = jnp.array
    F = np.zeros((T, 3)); wF = np.zeros(T); ci = np.zeros((T, 4)); wc = np.zeros((T, 4)); lar = np.tile([0., .045, 110., 7.], (T, 1)); ph = np.full(T, '#', dtype=object)
    prev = np.log([500., 1450., 2480.])
    for n, (p, a, b) in enumerate(seg):
        i0, i1 = int(round((a - t0) / DT)), int(round((b - t0) / DT)); ph[i0:i1] = p; q = p.rstrip('+')
        if q in PL and not p.endswith('+'):
            j = PL[q]; deg = dict(s=.06, z=.07).get(q, .10 if q == 'ʃ' else -.2); ci[i0:i1, j] = deg; wc[i0:i1, j] = 1
        if q == 'v': ci[i0:i1, 0] = .08; wc[i0:i1, 0] = 1
        if q in ('s', 'ʃ'): w = i1 - i0; lar[i0:i1, 1] = np.maximum(.045 + .17 * np.sin(np.pi * (np.arange(w) + .5) / w), .10)
        if q == 'z': lar[i0:i1, 1] = .09
        if p in ('p', 't', 'k'):                                     # opening gesture from mid-closure to voice onset
            rel = n + 1 < len(seg) and seg[n + 1][0] == p + '+'
            if rel: g0 = i1 - int(.05 / DT); g1 = int(round((seg[n + 1][2] - t0) / DT)); w = g1 - g0; lar[g0:g1, 1] = np.maximum(lar[g0:g1, 1], .045 + .2 * np.sin(np.pi * (np.arange(w) + .5) / w))
            else: lar[i0 + 1:i1 - 1, 1] = .02                        # unreleased, glottalized
        if q == 'n': lar[max(i0 - 8, 0):i1 - 2, 0] = .5
        if p.rstrip('+') in ('p', 't', 'k', 's', 'z', 'ʃ', 'd', 'g', 'b', 'ð') or p == 'n': continue
        for i in range(i0 + 1, i1 - 1):                              # auditory targets in vowels, glides, liquids
            f = lpc_formants(Y, FS, t[i], win=.022)
            if len(f) >= 3 and 220 < f[0] < 900 and 650 < f[1] < 2500 and 1500 < f[2] < 3500 and f[1] < f[2] - 250: F[i] = np.log(f[:3]); wF[i] = 1
    ok = np.where(wF > 0)[0]
    for j in range(3):                                               # running median, then only values close to it are kept
        v = np.array([np.median(F[ok[max(0, k - 4):k + 5], j]) for k in range(len(ok))]); F[:, j] = np.interp(np.arange(T), ok, v)
    F = np.stack([np.convolve(np.pad(F[:, j], 3, mode='edge'), np.hanning(9)[1:-1] / np.hanning(9)[1:-1].sum(), 'valid') for j in range(3)], 1)
    e = int(round((seg[-1][2] - t0) / DT)); lar[:14, 3] = np.linspace(2, 7, 14); lar[e:, 3] = np.maximum(7 - .5 * np.arange(T - e), 0)
    x = np.stack([np.interp(t - lag, FT['t'], FX[:, m]) for m in range(NO)], 1); x = np.clip(x, LO[:NO] + .02, HI[:NO] - .02); x[:, 8] = 0
    tol = np.array(TOL if use_posture else np.full(NO, 9.)); x0 = np.array(NEUTRAL); x0[:NO] = posture('@'); x0[OBS] = x[0, OBS]; x0[12] = 1.
    return Spec(J(F), J(wF), J([.02, .02, .06]), J(ci), J(wc), J(lar), J(x), J(tol)), J(x0), dict(t0=t0, T=T, t=t, x=x, ph=ph, lag=lag, seg=seg, vend=e)
if __name__ == '__main__':
    # alignment of each half of each sentence: ridge map trained on the items (film/sync.py), same constant removed
    import film.sync as fs_; M = fs_.features()
    from film.events import segment; y, fs, (lo, mid, hi), items = segment(); lagI = np.load('results/sync.npz')['ridge']; T = len(lo)
    X = np.c_[M['gap'], np.minimum(M['gap'], .6), M['jaw'], M['tb'], M['nas'] * 5, M['tb'][:, 1] ** 2, M['hy'], M['X'][:, ::9]]; X = np.c_[X, np.gradient(X[:, :6], axis=0)]; X = (X - X.mean(0)) / X.std(0)
    ed = np.maximum(np.c_[lo, mid, hi], [-60, -62, -72]); w = np.hanning(33); w /= w.sum(); ed = np.stack([np.convolve(e, w, 'same') for e in ed.T], 1); ed = (ed - ed.mean(0)) / ed.std(0)
    aud = lambda idx, l: ed[np.clip(((M['t'][idx] + l) * 1000).astype(int), 0, T - 1)]; fi = [np.where((M['t'] > i['start'] * .001 - .35) & (M['t'] < i['end'] * .001 + .3))[0] for i in items]
    A = np.c_[X[np.concatenate(fi)], np.ones(sum(map(len, fi)))]; W = np.linalg.solve(A.T @ A + 30 * np.eye(A.shape[1]), A.T @ np.concatenate([aud(f, l) for f, l in zip(fi, lagI)])); L = np.arange(-.2, .3, .005)
    for nm, a, b in (('S1 first', 46.95, 49.1), ('S1 second', 49.1, 51.1), ('S1', 46.95, 51.1), ('S2 first', 52.05, 53.9), ('S2 second', 53.9, 55.65), ('S2', 52.05, 55.65)):
        k = np.where((M['t'] > a) & (M['t'] < b))[0]; c = [((np.c_[X[k], np.ones(len(k))] @ W - aud(k, l)) ** 2).mean() for l in L]; print(nm, 'lag %.3f' % (L[np.argmin(c)] - .083), 'residual %.2f' % min(c))
    for nm, c in (("w", 47.09), ("top p", 50.135), ("have put p", 52.503), ("blood b", 52.80)):
        k = np.where(abs(M['t'] - c) < .12)[0]; g = M['gap'][k]; low = k[g < g.min() + .12]; print(nm, 'film mid %.3f' % M['t'][low].mean(), 'lag %.3f' % (c - M['t'][low].mean()), 'gap min %.2f' % g.min())
