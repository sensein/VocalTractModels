"""Where the error of the sentences sits: sounds with a region from three or more tokens of the items, sounds with one or two tokens, and sounds that the items do not have, for
every version of film/regions.py. Frames that stand next to an uncovered sound are also counted alone, because the tongue is still on its way there. Writes results/region_coverage.json"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); sys.argv = sys.argv[:1] + ['none']
from film.regions import *
def groups(c, e, R, known, near=2):
    """Group of each film frame: often, rare, none (no region), and whether a sound without a region is within `near` frames."""
    n = {p: sum(r[1] == p for r in R) for p in known}; t = c['t0'] + e['i'][:int(e['w'].sum())] * DT; g = np.array(['pause'] * len(t), object)
    for p, a, b in c['seg']: q = SAME.get(p.rstrip('+'), p.rstrip('+')); g[(t >= a) & (t < b)] = 'none' if q not in known else 'often' if n[q] > 2 else 'rare'
    u = np.where(g == 'none')[0]; return g, np.array([len(u) > 0 and np.abs(u - i).min() <= near for i in range(len(t))])
if __name__ == '__main__':
    L, C, known, idx = setup(); R = tokens(C, known); out = {}
    for si in (0, 1):
        D = pickle.load(open(f'{DATA}/regions_sentence{si}_1.0_0.05.pkl', 'rb')); g, nr = groups(D['case'], D['e'], R, known); o = out[f'sentence {si + 1}'] = {'frames': {k: int((g == k).sum()) for k in ('often', 'rare', 'none', 'pause')}, 'covered, away from uncovered sounds': int((np.isin(g, ('often', 'rare')) & ~nr).sum()), 'sounds without a region': sorted({p for p, _, _ in D['case']['seg'] if SAME.get(p.rstrip('+'), p.rstrip('+')) not in known})}; print(si + 1, o)
        for k, v in D['keep'].items(): r = measure(np.array(v['z']), None, D['e'], D['case']); f = np.array(r['per_frame']); cov = np.isin(g, ('often', 'rare')); o[k] = dict(all=round(float(f.mean()), 2), covered=round(float(f[cov].mean()), 2), often=round(float(f[g == 'often'].mean()), 2), rare=round(float(f[g == 'rare'].mean()), 2), covered_away=round(float(f[cov & ~nr].mean()), 2), without_region=round(float(f[g == 'none'].mean()), 2)); print(' ', k[:60], o[k])
        still = cm(np.median(LINE[U_], 0))[:40]; n = len(g); s_ = np.array([10 * np.hypot(*(D['e']['L'][q][:40][:, None] - still[None]).transpose(2, 0, 1)).min(1).mean() for q in range(n)]); o['still tongue'] = dict(all=round(float(s_.mean()), 2), covered=round(float(s_[cov].mean()), 2), without_region=round(float(s_[g == 'none'].mean()), 2)); print('  still', o['still tongue'])
    json.dump(out, open('results/region_coverage.json', 'w'), indent=1, ensure_ascii=False)
