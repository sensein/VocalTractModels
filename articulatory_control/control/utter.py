"""Goals for schwa-consonant-vowel items."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from control.sim import *; from vt.inverse import solve, VOWELS
import functools
PLACE = dict(p=0, b=0, m=0, t=1, d=1, n=1, s=1, z=1, k=2, g=2)
F_KNS = dict(E=(592, 1680, 2600), a=(645, 1140, 2470), i=(320, 2062, 2950), I=(518, 1791, 2545), ae=(662, 1701, 2568), U=(539, 1144, 2118), u=(333, 1124, 2058), **{'@': (510, 1450, 2480)})  # measured from the film's sound track; schwa set by hand
@functools.lru_cache(None)
def posture(v, an=KNS): return tuple(solve(F_KNS[v], an=an, reg=.25))
def smooth(a, n=7):
    k = np.hanning(n + 2)[1:-1]; k /= k.sum(); a = np.asarray(a, float); p = np.pad(a, ((n // 2, n // 2),) + ((0, 0),) * (a.ndim - 1), mode='edge'); return np.stack([np.convolve(p[:, j], k, 'valid') for j in range(a.shape[1])], 1)
def cv(c, v, t_schwa=.14, t_clo=.13, t_v=.32, lead=.10, ps=8.0, cdeg=None, ga_peak=None, ga_dur=None, an=KNS):
    """Item [ə C V]. Returns Spec and event indices."""
    n0, n1, n2 = [int(q / DT) for q in (lead + t_schwa, t_clo, t_v)]; T = n0 + n1 + n2; t = np.arange(T)
    vo = np.array(posture(v, an)); sc = np.array(posture('@', an)); F = np.where((t < n0)[:, None], np.log(F_KNS['@']), np.log(F_KNS[v]))
    wF = np.ones(T); wF[n0:n0 + n1] = 0; ci = np.zeros((T, 4)); wc = np.zeros((T, 4)); j = PLACE[c]
    deg = cdeg if cdeg is not None else (.06 if c in 'sz' else -.20); a, b = n0 - 2, n0 + n1
    ci[a:b, j] = deg; wc[a:b, j] = 1
    lar = np.tile([0., .045, 110., ps], (T, 1)); lar[:4, 3] = np.linspace(4., ps, 4)
    if c in 'ptks':                                 # glottal opening-closing gesture, peak near release
        pk = ga_peak if ga_peak is not None else .22; du = int((ga_dur if ga_dur is not None else .15) / DT); r = n0 + n1 + (0 if c != 's' else -int(.07 / DT)); s = np.arange(du); lar[r - du // 2:r - du // 2 + du, 1] = .045 + (pk - .045) * np.sin(np.pi * (s + .5) / du)
    if c in 'mn': lar[n0 - int(.05 / DT):n0 + n1, 0] = .5
    # context-free posture per phoneme for ART (consonant solved in a schwa context)
    con = [np.nan] * 4; con[j] = deg - .05; xc = solve(con=con, ref=sc, reg=.3, an=an)
    seq = np.where((t < n0)[:, None], sc, np.where((t < n0 + n1)[:, None], xc, vo)); sh = int(.045 / DT)
    art = smooth(np.concatenate([seq[sh:], np.tile(seq[-1:], (sh, 1))]), 9)
    # TD and SFC: vowels as constriction degrees of their own postures
    zv, zs = np.array(zout(jnp.array(vo)))[3:], np.array(zout(jnp.array(sc)))[3:]
    c_td = np.where((t < n0)[:, None], zs, zv); w_td = np.full((T, 4), .6); w_td[:, 1] = .15; w_td[:, 0] = np.where(t < n0, 0., .6 if v in ('u', 'U') else 0.); k = slice(a - sh // 2, b - sh // 2); c_td[k, j] = deg; w_td[k] = np.minimum(w_td[k], .3); w_td[k, j] = 1
    xn = np.where((t < n0 - sh)[:, None], sc, vo)
    J = lambda q: jnp.array(q)
    S = Spec(J(F), J(wF), J([.02, .02, .06]), J(ci), J(wc), J(lar), J(art)); S_td = S._replace(c=J(c_td), wc=J(w_td), xref=J(xn))
    x0 = np.array(NEUTRAL); x0[:NO] = sc; x0[12] = 4.0
    return S, S_td, dict(clo=n0, rel=n0 + n1, T=T, x0=J(x0), art=J(art))
