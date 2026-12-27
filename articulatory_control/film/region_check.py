"""Do the sounds of the sentences lie inside the regions learned from the items? Asked of the film itself, without any controller: formants and constrictions
follow from the traced contour. The same is asked of item tokens kept out of the learning. Writes results/region_check.json"""
import sys; sys.argv = sys.argv[:1] + ['none']; import pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.regions import *
def excess(x, mid, half): h = np.where(np.array(half)[:9] > 50, np.inf, np.array(half)[:9]); return np.maximum(np.abs(x - np.array(mid)[:9]) - h, 0) / np.array(TOLF)[:9], np.isfinite(h)
if __name__ == '__main__':
    out = {}
    for kappa in (1., 2.):
        rows = []; L, C, known, idx = setup(); R = tokens(C, known)
        for n, p, x, d in R:          # every token against the regions of the other items
            if sum(r[1] == p for r in R if r[0] != n) < 2: continue
            m_, h_, _ = regions(R, known, kappa, leave=[n]) if p in {r[1] for r in R if r[0] != n} and all(any(r[1] == q for r in R if r[0] != n) for q in known) else (None,) * 3
            if m_ is not None: rows.append(('items', p, d, *excess(x, m_[idx[p]], h_[idx[p]])))
        m_, h_, _ = regions(R, known, kappa)
        for si in (0, 1):
            c = case([s for s in SEG[si]], LAGS[si], 's'); T_s = tokens([(c, LAGS[si])], known); rows += [(f'sentence {si + 1}', p, d, *excess(x, m_[idx[p]], h_[idx[p]])) for _, p, x, d in T_s if sum(r[1] == p for r in R) >= 2]
        for g in ('items', 'sentence 1', 'sentence 2'):
            for kind in ('vowel', 'consonant'):
                q = [r for r in rows if r[0] == g and (r[1] in CC) == (kind == 'consonant')]
                if not q: continue
                E_ = np.array([r[3] for r in q]); U_1 = np.array([r[4] for r in q]); share = np.array([(E_[U_1[:, i], i] == 0).mean() if U_1[:, i].any() else np.nan for i in range(9)]); out[f'{g}, {kind}, half-width {kappa:g} sd'] = dict(n=len(q), inside=dict(zip(FN, share.round(2).tolist())), mean_inside=round(float(np.nanmean(share)), 2)); print(kappa, g, kind, len(q), dict(zip(FN, share.round(2).tolist())), 'mean', np.nanmean(share).round(2))
    json.dump(out, open('results/region_check.json', 'w'), indent=1)
