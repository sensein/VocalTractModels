"""What the fits of the deformable tongue to the film show: distances, activations by sound, how large the midsagittal area is in the film and in the model, and how
well each activation is fixed by the contour. Reads DATA/fe/t*.npz and s*.npz (film/fit_hydrostat.py). Writes results/hydrostat_fit.json."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.fit_hydrostat import *; import glob; from collections import defaultdict
def area(P): x, y = P.T; return abs((x * np.roll(y, -1) - y * np.roll(x, -1)).sum()) / 2
def film_area(k):
    """Midsagittal area between the traced contour, the mental spine, and the hyoid, cm2."""
    return area(np.vstack([cm(LINE[k]), cm(OL.SPINE[k]), cm(HY[k] - np.median(HY[SEL], 0) + [186., 214.])]))
def load(kind):
    R = [np.load(f, allow_pickle=True) for f in sorted(glob.glob(f'{DATA}/fe/{kind}?.npz'))]; k = np.concatenate([r['k'] for r in R]); o = np.argsort(k); return k[o], *(np.concatenate([r[n] for r in R])[o] for n in ('x', 'a', 'd', 'tip', 'minj'))
if __name__ == '__main__':
    m = make(); ref = reference(m.X, m.quad); A0 = ref[1].sum(); F = targets(); out = dict(muscles=dict(zip(SH, MUS))); pc = lambda v: np.percentile(v, [50, 90]).round(2).tolist()
    for kind, nm in [q for q in (('t', 'all sounds of the film'), ('s', 'sentences, every frame')) if glob.glob(f'{DATA}/fe/{q[0]}0.npz')]:
        k, x, a, d, tip, mj = load(kind); q = np.median(d, 1); ar = np.array([reference(v, m.quad)[1].sum() for v in x]) / A0; fa = np.array([film_area(j) for j in k]); out[nm] = dict(frames=len(k), distance_mm=pc(d), median_per_frame_mm=pc(q), tip_mm=pc(tip), smallest_element_over_rest=[round(float(v), 2) for v in np.percentile(mj, [0, 5, 50])], highest_activation_percent=[round(100 * float(v)) for v in np.percentile(a.max(1), [50, 90, 100])], area_film_sd_percent=round(100 * float(fa.std() / fa.mean()), 1), area_film_range_cm2=[round(float(v), 1) for v in np.percentile(fa, [5, 50, 95])], area_model_sd_percent=round(100 * float(ar.std()), 1), area_correlation=round(float(np.corrcoef(ar, fa)[0, 1]), 2))
        if kind == 't':
            D = defaultdict(list)
            for j, v, e in zip(k, a, q): w, c = F[j].split(', '); w = w.replace("'", ''); D[(w[3] if len(w) > 3 else w[1]) if c == 'vowel' else c].append((v, e))
            out['activation by sound, percent'] = {c: dict(n=len(v), mm=round(float(np.median([e for _, e in v])), 2), **{SH[i]: int(round(100 * u[i])) for u in [np.mean([z for z, _ in v], 0)] for i in np.argsort(-u)[:6] if u[i] > .03}) for c, v in D.items()}
            V = {c: np.mean([z for z, _ in D[c]], 0) for c in 'iɪɛæɑʊu' if c in D}; T = {m_: {c: int(round(100 * v[SH.index(m_)])) for c, v in V.items()} for m_ in ('GGp', 'GGa', 'SG', 'HG', 'SLf', 'SLb', 'MH')}; hi = lambda m_, a_, b_: float(np.mean([V[c][SH.index(m_)] for c in a_])) > float(np.mean([V[c][SH.index(m_)] for c in b_])) + .01
            out['vowels against recorded muscle activity'] = dict(percent=T, source='Alfonso, Honda, and Baer (1983), ICPhS, /əpVp/, described in words; Waltl and Hoole (2008), five German speakers: GGp and GGa high front, HG low and back, SG high back', agrees={'GGp higher in /i u/ than in /æ ɑ/': hi('GGp', 'iu', 'æɑ'), 'GGa higher in front than in back vowels': hi('GGa', 'iɛæ', 'ɑu'), 'SG highest in high back vowels': max(V, key=lambda c: V[c][SH.index('SG')]) in 'uʊ', 'HG higher in low and back than in front vowels': hi('HG', 'ɑuʊ', 'iɪɛ'), 'HG highest in /ɑ/': max(V, key=lambda c: V[c][SH.index('HG')]) == 'ɑ', 'SG higher in /u ɑ/ than in front vowels': hi('SG', 'uɑ', 'iɛæ'), 'MH higher in front than in back vowels': hi('MH', 'iɛæ', 'ɑu')})
            f = Tissue(); r_ = tuple(map(jnp.array, ref)); S = np.r_[np.array(m.top)[1:], np.array(m.under)[1:]]; fix = jnp.concatenate([m.jaw, m.hyo]); W = []
            for j, v, y in list(zip(k, a, x))[::6]:          # which changes of the activations keep the surface within 0.5 mm
                y = jnp.array(y); v = jnp.array(v); K = stiffness(y, m, r_, v, f, palate); K = K.at[jnp.r_[2 * fix, 2 * fix + 1], :].set(0.).at[:, jnp.r_[2 * fix, 2 * fix + 1]].set(0.).at[jnp.r_[2 * fix, 2 * fix + 1], jnp.r_[2 * fix, 2 * fix + 1]].set(1.); J = np.array(response(m, r_, v, f, y, K, fix, palate)).reshape(-1, 2, len(MUS)); T = np.gradient(np.array(y)[np.array(m.top)], axis=0); T = np.vstack([T[1:], np.gradient(np.array(y)[np.array(m.under)], axis=0)[1:]]); N_ = np.c_[-T[:, 1], T[:, 0]] / np.hypot(*T.T)[:, None]; JN = np.einsum('ni,nim->nm', N_, J[S]); C = np.linalg.inv(JN.T @ JN / len(S) / .05 ** 2 + np.eye(len(MUS)) / .15 ** 2); W.append(np.sqrt(np.diag(C)))
            out['uncertainty of each activation, percent (0.5 mm error of the contour, 15 when nothing is known)'] = {s: int(round(100 * v)) for s, v in zip(SH, np.median(W, 0))}
    json.dump(out, open('results/hydrostat_fit.json', 'w'), indent=1, ensure_ascii=False); print(json.dumps(out, ensure_ascii=False))
