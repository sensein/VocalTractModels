"""Does the tissue reach the traced tip? Brightness along the middle of the triangle, from 5 mm inside to 4 mm beyond the tip, minus the brightness of the
background on both sides of it, averaged over the frames of each closure. The end is where it falls to a quarter of the brightness of the patch. The
film's own blur (about 0.7 mm) sets the limit. A sharp corner of 75 degrees
seen through a blur of 0.9 mm would keep a quarter of the brightness right at its point and half of it 0.8 mm inside. In the film the average picture of
the closures reaches a quarter 0.5 mm and a third 1.2 mm inside the traced point, so the marks put the lower corner of the bright patch about 0.8 mm too
far out. That corner is no longer used as the tip: the tip is the foremost point of the upper surface (film/outline.py). A still picture of a closure can't tell a round tip from a triangular one (the blur is too large for that); frames in motion can. results/tip_end.json"""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.free_contour import *; from film.mark_sets import closures
def axis(P):
    """Tip, unit vector along the middle of the triangle (inward), and across it."""
    a = P[TIP]; u = P[34] - a; v = P[43] - a; u, v = u / np.hypot(*u), v / np.hypot(*v); d = u + v; d /= np.hypot(*d); return a, d, np.array([-d[1], d[0]])
S = np.arange(-11., 17., 1.)          # px along the axis; positive is inside
def profile(R, P):
    a, d, c = axis(P); f = lambda s, w: map_coordinates(R, [(a + s[:, None] * d + w * c)[:, 1] - Y0, (a + s[:, None] * d + w * c)[:, 0] - X0], order=1); half = np.clip(S, 0, None) * .35; mid = np.mean([f(S, q) for q in (-1., 0., 1.)], 0); out = np.mean([f(np.full(len(S), -8.), q) for q in (-6., -3., 0., 3., 6.)], 0); return mid - out.mean()
if __name__ == '__main__':
    R = np.load(f'{DATA}/single_s1.npy', mmap_mode='r'); Z = np.load(f'{DATA}/tongue_free_all.npz'); V, N = [], []
    for c, n, a, b in closures():
        k = np.arange(int(np.ceil(a * 30.005)), int(b * 30.005) + 1) - 48
        if len(k) < 1: k = np.array([int(round((a + b) / 2 * 30.005)) - 48])
        V.append(np.mean([profile(np.array(R[j]), Z['P'][j]) for j in k], 0)); N.append((c, n, int(k[0]) + 48))
    V = np.array(V); m = V.mean(0); top = m[S > 6].max(); print('mean profile (px from the tip, share of the patch)', [(int(s), round(float(v / top), 2)) for s, v in zip(S, m)])
    ends = []
    for v in V:
        t = v[S > 4].max(); j = int(np.where(S > 4)[0][0] + v[S > 4].argmax())
        while j > 0 and v[j] > .25 * t: j -= 1
        ends.append(S[j] / 2.8)
    ends = np.array(ends); print('end of the tissue, mm inside the traced tip, closures: median, 10%, 90%', np.percentile(ends, [50, 10, 90]).round(2)); print([(a, b, c, round(float(e), 1)) for (a, b, c), e in zip(N, ends)]); json.dump(dict(profile_px=S.tolist(), profile=(m / top).round(3).tolist(), end_mm_inside=np.percentile(ends, [10, 50, 90]).round(2).tolist()), open('results/tip_end.json', 'w'), indent=1)
