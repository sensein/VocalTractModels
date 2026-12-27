"""What is left when the stored commands of film/posture_choice.py are used in the sentences? The difference between the traced contour and the resting surface, in the middle of each covered
sound, is split into a shift that all sounds of a sentence share (a setting), a part that follows the sounds before and after, and the rest. Points on the contour are matched by their
share of its length. Exploratory: written after the choice runs had been seen. Writes results/posture_residual.json"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); sys.argv = sys.argv[:1] + ['none']
from film.posture_choice import *
def along(P, n=40): s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; u = np.linspace(0, s[-1], n); return np.stack([np.interp(u, s, P[:, i]) for i in (0, 1)], 1)
if __name__ == '__main__':
    S, P = stored(); known = S['known']; idx = {p: i for i, p in enumerate(known)}; R = tokens(lagged(), known); CI = lagged(); CS, ES = sentence_set(known, idx); surf = lambda u: along(np.array(surface(rest(u[:NA], u[NA:]))[:NT])); T_ = {}
    for nm, C in (('items', CI), ('sentence 1', CS[:1]), ('sentence 2', CS[1:])):
        X, F, N, D = [], [], [], []
        for c, l in C:
            q = phones(c['seg'], known); allp = [(SAME.get(p.rstrip('+'), p.rstrip('+')), a, b) for p, a, b in c['seg'] if not p.endswith('+')]
            for p, a, b in q: k = np.clip(np.round((np.array([a + .45 * (b - a), a + .7 * (b - a)]) - l) * FPS).astype(int) - 48, 0, len(LINE) - 1); F.append(np.mean([along(cm(LINE[i])[:40]) for i in k], 0)); X.append(surf(P[idx[p]])); j = [i for i, z in enumerate(allp) if z[1] == a][0]; nb = [surf(P[idx[allp[i][0]]]) if 0 <= i < len(allp) and allp[i][0] in known else None for i in (j - 1, j + 1)]; N.append(nb); D.append(b - a)
        T_[nm] = dict(E=np.array(F) - np.array(X), X=np.array(X), N=N, D=np.array(D))
    mm = lambda E: round(float(10 * np.sqrt((E ** 2).sum(-1)).mean()), 2); out = {}
    def follow(t):          # how far the neighbors' stored postures lie from this sound's
        return np.stack([np.stack([np.zeros((40, 2)) if n is None else n - x for n in nb]) for nb, x in zip(t['N'], t['X'])])
    def coef(t, E): Z = follow(t).transpose(1, 0, 2, 3).reshape(2, -1); return np.linalg.solve(Z @ Z.T + 1e-3 * np.eye(2), Z @ E.ravel())
    B = {n: T_[n]['E'].mean(0) for n in T_}; W = {n: coef(T_[n], T_[n]['E'] - B[n]) for n in T_}
    for n in T_:
        t = T_[n]; E = t['E']; o = out[n] = dict(sounds=len(E), stored_command=mm(E), own_shift=mm(E - B[n])); ot = {'sentence 1': 'sentence 2', 'sentence 2': 'sentence 1', 'items': 'items'}[n]; o['shift of the other sentence'] = mm(E - B[ot]); o['neighbors, weights from the items (before, after)'] = [W['items'].round(2).tolist(), mm(E - np.einsum('k,nkpc->npc', W['items'], follow(t)))]; o['neighbors, weights from the other sentence'] = [W[ot].round(2).tolist(), mm(E - np.einsum('k,nkpc->npc', W[ot], follow(t)))]; o['shift and neighbors of the other sentence'] = mm(E - B[ot] - np.einsum('k,nkpc->npc', W[ot], follow(t))); o['shift, mm: forward and up at root, back, top, blade, tip'] = (10 * B[n][[2, 10, 20, 30, 39]]).round(1).tolist(); print(n, o)
    json.dump(out, open('results/posture_residual.json', 'w'), indent=1)
