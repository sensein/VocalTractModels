"""The 26 items, optimized as in film/optimize.py."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.optimize import *
from multiprocessing import get_context
def one(i):
    e = EV[i]; S, x0, m = spec(e, LAG_S[i]); u, h = optimize(S, x0, TT, tolerance(S), n1=500, n2=120); o = finish(S, x0, m, u, TT); st = pack(o, S, m, u); st['name'] = e['item']; w = slice(20, m['vend']); st['rms'] = np.sqrt(((st['x'][w][:, OBS] - m['x'][w][:, OBS]) ** 2).mean(0)); st['Ferr'] = score(S, o)['F']; st['ic'], st['ir'], st['C'] = m['ic'], m['ir'], m['C']; return st
if __name__ == '__main__':
    part, n = int(sys.argv[1]), int(sys.argv[2]); R = [one(i) for i in range(part, 26, n)]; pickle.dump(R, open(f'{DATA}/opt_items_{part}.pkl', 'wb')); print(part, 'rms', np.median([r['rms'] for r in R], 0).round(3), 'F %', np.median([r['Ferr'] for r in R], 0).round(1))
