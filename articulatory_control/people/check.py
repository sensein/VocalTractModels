"""Does the reduced talker reproduce the full tract model? Same +25% F1 shift in a held vowel."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from people.talker import *; from scipy.optimize import least_squares
E = json.load(open('results/perturb_E12.json')); c = -np.array(E['E1']['DIVA']['curve'])[60:]; P = np.log(1.25); t = np.arange(len(c)) * DT
f = lambda v: run(Talker(v[0], v[1], v[2], 0., v[3], omega=v[4]), [P], n=len(c))[0][0]; r = least_squares(lambda v: f(v) - c, [2.4, 4., .1, 4., 30.], bounds=([0, 0, .05, 0, 10], [20, 40, .2, 20, 80]), diff_step=.02, x_scale=[1, 1, .01, 1, 10]); print('fitted', r.x.round(3), 'rms', np.sqrt((r.fun ** 2).mean()).round(4), 'of a response of', abs(c).max().round(3)); json.dump(dict(par=r.x.tolist(), rms=float(np.sqrt((r.fun ** 2).mean())), size=float(abs(c).max())), open('results/reduced_check.json', 'w'))
