"""How much does this speaker vary from token to token? Traced contours in the middle of each sound, for pairs of tokens of the same sound: in the same surroundings (same sound before and after),
with the same next sound, and in different surroundings; within the items, within the sentences, and between them. No rule that knows only the sounds can do better than about the first
of these divided by the square root of 2. Writes results/token_spread.json"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); sys.argv = sys.argv[:1] + ['none']
from film.posture_choice import *
def dist(A, B): return 5 * float(np.hypot(*(A[:, None] - B[None]).transpose(2, 0, 1)).min(1).mean() + np.hypot(*(A[:, None] - B[None]).transpose(2, 0, 1)).min(0).mean())
if __name__ == '__main__':
    S, P = stored(); known = S['known']; CI = lagged(); CS, _ = sentence_set(known, None); T_ = []
    for g, C in (('items', CI), ('sentences', CS)):
        for n, (c, l) in enumerate(C):
            a_ = [(SAME.get(p.rstrip('+'), p.rstrip('+')), a, b) for p, a, b in c['seg'] if not p.endswith('+')]
            for i, (p, a, b) in enumerate(a_):
                if p in known: k = np.clip(np.round((np.array([a + .45 * (b - a), a + .7 * (b - a)]) - l) * FPS).astype(int) - 48, 0, len(LINE) - 1); T_.append((g, (g, n), p, a_[i - 1][0] if i else '#', a_[i + 1][0] if i + 1 < len(a_) else '#', [cm(LINE[q])[:40] for q in k]))
    D = {}
    for i in range(len(T_)):
        for j in range(i):
            s, t = T_[j], T_[i]
            if s[2] != t[2]: continue
            w = s[0] if s[0] == t[0] else 'items and sentences'; k = 'same before and after' if s[3:5] == t[3:5] else 'same next sound' if s[4] == t[4] else 'other surroundings'; D.setdefault((w, k), []).append((s[2], np.mean([dist(a, b) for a, b in zip(s[5], t[5])])))
    out = {}
    for (w, k), v in sorted(D.items()): by = {}; [by.setdefault(p, []).append(d) for p, d in v]; m = float(np.mean([np.mean(x) for x in by.values()])); out[f'{w}, {k}'] = dict(pairs=len(v), sounds=len(by), distance_mm=round(m, 2), limit_mm=round(m / 2 ** .5, 2)); print(w, '|', k, out[f'{w}, {k}'])
    json.dump(out, open('results/token_spread.json', 'w'), indent=1)
