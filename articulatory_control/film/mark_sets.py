"""Closures and constrictions of the tongue tip in the film: which frames they cover."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); import numpy as np
def closures(sounds='tdnsz'):
    """(sound, item or sentence, start, end) on the picture's clock, s."""
    from film.fit_controller import EV, LAG_S; from film.sentences import SEG; from film.fit_sentences import LAGS; out = []
    for e, l in zip(EV, LAG_S):
        n = e['item'].replace("'", '')
        for a, b in (('clo', 'burst'), ('nc', 'nr'), ('con', 'v_on'), ('clo2', 'burst2')):
            if e.get(a):
                c = {'clo': n[2], 'nc': 'n', 'con': n[2], 'clo2': n[-1]}[a]
                if c in sounds: out.append((c, n, e[a] * .001 - l, (e.get(b) or e[a] + 110) * .001 - l))
    for i in (0, 1): out += [(p, f'sentence {i + 1}', a - LAGS[i], b - LAGS[i]) for p, a, b in SEG[i] if p in sounds]
    return out
def closure_frames(): return sorted({int(f) - 48 for _, _, a, b in closures() for f in np.arange(np.ceil(a * 30.005), b * 30.005)})
