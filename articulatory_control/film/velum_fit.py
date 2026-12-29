"""Velum control fitted to the film: each /n/ is one opening command (on time, off time, size) to a critically damped velum."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.sentences import *; from film.fit_sentences import LAGS; from scipy.optimize import least_squares
AREA = 1.5       # cm^2 of port per cm of traced width: an assumed lateral extent, not visible in a side view
PORT = np.load(f'{DATA}/velum_shape.npz')['port']; PT = (np.arange(len(PORT)) + 48) / 30.005
def port_area(t, lag): return AREA * np.maximum(np.interp(t - lag, PT, PORT) - .03, 0)
def response(q, t, w): on, off, a = q; f = lambda s: np.where(s > 0, 1 - (1 + w * s) * np.exp(-w * np.maximum(s, 0)), 0.); return a * (f(t - on) - f(t - off))
if __name__ == '__main__':
    TOK = [('sentence 1', s, SEG[0], LAGS[0]) for s in range(len(SEG[0])) if SEG[0][s][0] == 'n'] + [('sentence 2', s, SEG[1], LAGS[1]) for s in range(len(SEG[1])) if SEG[1][s][0] == 'n']; i = [e['item'] for e in EV].index("hə'nɛ"); TOK.append(("hə'nɛ", 0, [('n', EV[i]['nc'] * .001, EV[i]['nr'] * .001)], LAG_S[i])); W = np.linspace(10, 80, 15); D = []
    for nm, s, seg, lag in TOK: a, b = seg[s][1:]; t = np.arange(a - .35, b + .20, 1 / 30.005); D.append((nm, a, b, t, port_area(t, lag)))
    best = None
    for w in W:                                                      # one speed for all tokens
        R = [min((least_squares(lambda q: (response(q, t, w) - y) / .03, [a - d0, b - d0, y.max() * 1.2], bounds=([a - .5, a - .1, 0], [a + .05, b + .15, 1.5])) for d0 in (.03, .08, .13)), key=lambda r: r.cost) for _, a, b, t, y in D]; c = sum(r.cost for r in R)
        if best is None or c < best[0]: best = (c, w, R)
    _, w, R = best; print('velum natural frequency', w, 'rad/s'); out = []
    for (nm, a, b, t, y), r in zip(D, R): f = response(r.x, t, w); p = t[np.argmax(y > .3 * y.max())]; out.append(dict(token=nm, start=a, peak=float(y.max()), rms=float(np.sqrt(((f - y) ** 2).mean())), on_lead=float(a - r.x[0]), off_lead=float(b - r.x[1]), open_lead=float(a - p))); print({k: (round(v, 3) if not isinstance(v, str) else v) for k, v in out[-1].items()})
    oral = np.concatenate([port_area(np.arange(a, b, .01), LAGS[i]) for i in (0, 1) for p, a, b in SEG[i] if p in ('t', 'd', 'k', 'g', 'p', 'b', 's', 'z', 'ʃ')]); nas = np.concatenate([port_area(np.arange(a, b, .01), LAGS[i]) for i in (0, 1) for p, a, b in SEG[i] if p == 'n']); print('port area, obstruents median %.3f (90%% %.3f), nasals %.3f' % (np.median(oral), np.percentile(oral, 90), np.median(nas)))
    json.dump(dict(w=float(w), tokens=out, obstruent=float(np.median(oral)), nasal=float(np.median(nas))), open('results/velum.json', 'w'), indent=0)
