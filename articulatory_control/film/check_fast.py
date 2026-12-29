"""Distance of a tongue trace from the points marked in single frames around fast events of the two sentences. Also the movement between
the two frames of an event, marked against traced."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np; from film.track_tongue import CEN, ANG, S0
M = json.load(open(pathlib.Path(__file__).parent / 'marks/tongue_fast.json'))['frames']; PX = 2.8
def pol(P): d = np.asarray(P, float) - CEN; return np.degrees(np.arctan2(-d[:, 1], d[:, 0])), np.hypot(*d.T)
def dist(P, C):
    """Signed distance of points P from the curve C (positive: the curve lies outside, too far from the tongue's middle), in mm."""
    P, C = np.asarray(P, float), np.asarray(C, float); a, b = C[:-1], C[1:]; t = np.clip(((P[:, None] - a) * (b - a)).sum(-1) / ((b - a) ** 2).sum(-1).clip(1e-9), 0, 1); q = a + t[..., None] * (b - a); d = np.hypot(*(P[:, None] - q).transpose(2, 0, 1)); i = d.argmin(1); Q = q[np.arange(len(P)), i]; return np.sign(np.hypot(*(Q - CEN).T) - np.hypot(*(P - CEN).T)) * d.min(1) / PX
def curve_mark(m, ang):
    a, r = pol(m); o = np.argsort(a); return np.interp(ang, a[o], r[o], left=np.nan, right=np.nan)
def evaluate(curve, end=None, show=False, sets=('test', 'tune')):
    """curve(k) gives points root to tip in head pixels, k = film frame - 48. Returns per set: contour error of the front, tip error, movement ratio."""
    out = {}
    for s in sets:
        e, r, tip, mv = [], [], [], []
        for f, m in M.items():
            if m['set'] != s: continue
            C = curve(int(f) - S0); d = dist(m['front'], C); e.append(d); r += list(dist(m['rear'], C)) if m['rear'] else []; P = np.array(m['front']); p = P[np.argmax(P @ [1, .3])]; q = C[len(C) // 2:]; q = q[np.argmax(q @ [1, .3])]; tip.append((q - p) / PX)
            g = str(int(f) + 1)
            if g in M and M[g]['event'] == m['event']:
                an = np.arange(24, 84, 6.); A, B = curve_mark(m['front'], an), curve_mark(M[g]['front'], an); a2, r2 = pol(C); b2, s2 = pol(curve(int(g) - S0)); z = lambda a, r: np.interp(an, np.sort(a), r[np.argsort(a)]); mv.append(np.c_[B - A, z(b2, s2) - z(a2, r2)][np.isfinite(A + B)] / PX)
        e1 = np.concatenate(e); t = np.array(tip); v = np.concatenate(mv); big = np.abs(v[:, 0]) > 1.5; out[s] = dict(front=np.percentile(np.abs(e1), [50, 90]).round(2).tolist(), bias=round(float(np.median(e1)), 2), rear=np.percentile(np.abs(r), [50, 90]).round(2).tolist(), tip=np.percentile(np.hypot(*t.T), [50, 90]).round(2).tolist(), slope=round(float((v[big, 0] * v[big, 1]).sum() / (v[big, 0] ** 2).sum()), 2), rms_move=round(float(np.sqrt((v[:, 0] ** 2).mean())), 2))
    return out
def worst(curve):
    d = {f: float(np.median(np.abs(dist(m['front'], curve(int(f) - S0))))) for f, m in M.items()}; return sorted(((round(v, 1), f, M[f]['set']) for f, v in d.items()), reverse=True)[:16]
if __name__ == '__main__':
    from film import outline as O; c = lambda k: O.TP[k][:O.NT[k]]; print(evaluate(c)); print(worst(c))
