"""Distance from the points marked by an AI system (film/marks/) to a trace. Reports median and 90th percentile in pixels, 28 pixels per cm."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
M = pathlib.Path(__file__).parent / 'marks'
def to_line(p, L):
    """Distance from points p to the polyline L."""
    p = np.atleast_2d(np.asarray(p, float)); L = np.asarray(L, float); a, d = L[:-1], np.diff(L, axis=0); t = np.clip(((p[:, None] - a) * d).sum(-1) / np.maximum((d ** 2).sum(-1), 1e-9), 0, 1); return np.linalg.norm(p[:, None] - a - t[..., None] * d, axis=-1).min(1)
def velum(f):
    """f(frame index) gives rear and front edges as polylines that share the tip as their last point."""
    J = {int(k): v for k, v in json.load(open(M / 'velum.json')).items() if k != 'note'}; R = {}
    for q, m in J.items():
        a, b, tip = f(q - 48); g = 'open' if m['state'][0] == 'o' or 'closing' in m['state'] else 'shut'
        e = np.r_[to_line(m['rear'], a), to_line(m['front'], b)]; R[q] = (g, to_line(m['rear'], a), to_line(m['front'], b), np.hypot(*(np.array(m['tip']) - tip)) if m['tip'] else np.nan)
    return R
def table(R, name):
    s = lambda v: f'{np.median(v):.1f} ({np.percentile(v, 90):.1f})'
    for g in ('open', 'shut', 'all'): z = [r for r in R.values() if g in (r[0], 'all')]; t = np.array([r[3] for r in z]); print(name, g, len(z), 'frames: rear', s(np.concatenate([r[1] for r in z])), 'front', s(np.concatenate([r[2] for r in z])), 'tip', s(t[np.isfinite(t)]))
def tract(parts, marks=('velum', 'tract')):
    """parts(frame) gives the outline as in outline.parts. Distance in pixels from the marked points of each structure to the nearest part of that name, per structure and set."""
    R = {}
    for s in marks:
        for q, m in json.load(open(M / f'{s}.json')).items():
            if q == 'note': continue
            P = parts(int(q) - 48); near = lambda p, n: np.min([to_line(p, v[1]) for v in P if v[0].startswith(n) and len(v[1]) > 1], axis=0); a = [v[1] for v in P if v[0] == 'Velum']; g = 'open' if m['state'].startswith('o') or 'closing' in m['state'] else 'shut'
            for name, key, part in (('velum rear', 'rear', 'Velum'), ('velum front', 'front', 'Velum'), ('velum tip', 'tip', 'Velum'), ('rear wall', 'wall', 'Rear'), ('tongue dorsum', 'tongue', 'Tongue'), ('tongue root', 'root', 'Tongue')):
                if m.get(key): R.setdefault((s, name), []).extend(near(m[key], part))
            if m.get('larynx'): A = [v[1] for v in P if v[0] == 'Larynx'][0]; R.setdefault((s, 'larynx height'), []).append(abs(A[:, 1].min() - m['larynx'][1]))
    return R
if __name__ == '__main__':
    import pickle; from film import outline as O; from film.paths import DATA
    N = tract(O.parts); f = lambda v: f'{np.median(v) / 2.8:.1f} ({np.percentile(v, 90) / 2.8:.1f})'; B = pathlib.Path(DATA) / 'old_outline.pkl'; Z = tract(lambda k, P=pickle.load(open(B, 'rb'))['parts']: P[k]) if B.exists() else {}; print('distance to marks in mm, median (90th percentile)')
    for k, v in N.items(): print(*k, len(v), 'points: before', f(Z[k]) if k in Z else '', 'now', f(v))
