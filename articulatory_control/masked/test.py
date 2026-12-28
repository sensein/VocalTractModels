"""Tests on sentences left out: movement and hearing made from the plan alone, hearing from movement, movement from hearing. Agreement, size, speed, and how far two versions differ.

    python masked/test.py --data test.pkl --run run [--speaker 0]"""
import argparse, os, pickle, sys
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from masked.net import Net, Scale, fill, K
from masked.lengths import Lengths, draw
def load(path, npl, spk):
    c = torch.load(path, map_location='cpu', weights_only=False); a = c['args']; n = Net(npl, a['width'], a['heads'], a['depth'], spk); n.load_state_dict(c['avg']); S = Scale.__new__(Scale); S.__dict__.update(c['scale']); return n.eval(), S, a['kind'], c['n']
speed = lambda m: np.sqrt((np.diff(m[:, :12], axis=0) ** 2).sum(1)).mean()
r = lambda a, b: np.mean([np.corrcoef(a[:, j], b[:, j])[0, 1] for j in range(a.shape[1])])
def movement(n, A, B): c = lambda j: np.mean([np.corrcoef(a[:, j], b[:, j])[0, 1] for a, b in zip(A, B)]); print(n.ljust(42), 'movement r %.2f size %.2f speed %.2f | pitch r %.2f size %.2f | loudness r %.2f' % (np.mean([r(a[:, :12], b[:, :12]) for a, b in zip(A, B)]), np.mean([a[:, :12].std(0).mean() / b[:, :12].std(0).mean() for a, b in zip(A, B)]), np.mean([speed(a) / speed(b) for a, b in zip(A, B)]), c(12), np.mean([a[:, 12].std() / b[:, 12].std() for a, b in zip(A, B)]), c(13)), flush=True)
def hearing(n, A, B):
    """Slow part: averages of 10 ms. Fast part: what is left within 10 ms (pulses of the voice, bursts)."""
    f = lambda h: h.reshape(-1, 10, 48); s = lambda h: f(h).mean(1); q = lambda h: f(h) - f(h).mean(1, keepdims=True); print(n.ljust(42), 'hearing slow part r %.2f size %.2f | fast part r %.2f size %.2f' % (np.mean([r(s(a), s(b)) for a, b in zip(A, B)]), np.mean([s(a).std(0).mean() / s(b).std(0).mean() for a, b in zip(A, B)]), np.mean([np.corrcoef(q(a).ravel(), q(b).ravel())[0, 1] for a, b in zip(A, B)]), np.mean([q(a).std() / q(b).std() for a, b in zip(A, B)])), flush=True)
if __name__ == '__main__':
    a = argparse.ArgumentParser(); a.add_argument('--data', required=True); a.add_argument('--run', required=True); a.add_argument('--out', default=''); a.add_argument('--threads', type=int, default=2); a = a.parse_args(); torch.set_num_threads(a.threads); D = pickle.load(open(a.data, 'rb')); te = [q for q in D if q['spk'][0] == 1] if len(D[0]['spk']) == 2 else D; O = {}; M = [q['m'] for q in te]; H = [q['h'].astype('float32') for q in te]
    if os.path.exists(a.run + '/lengths.pt'):
        c = torch.load(a.run + '/lengths.pt', weights_only=False); ln = Lengths(c['net']['p.weight'].shape[1], spk=len(te[0]['spk'])); ln.load_state_dict(c['net']); ln.eval(); L = [[draw(ln, c['st'], q['words'], q['spk'], s) for q in te] for s in range(4)]; A = [draw(ln, c['st'], q['words'], q['spk'], 9, n=24) for q in te]; R = [q['d'] for q in te]; u = lambda X: np.concatenate([np.log(x[1:-1]) for x in X]); rr = lambda X, Y: np.corrcoef(u(X), u(Y))[0, 1]
        print('lengths: one version r %.2f spread %.2f whole %.2f; two versions with each other r %.2f; average of 24 r %.2f spread %.2f' % (np.mean([rr(l, R) for l in L]), u(L[0]).std() / u(R).std(), np.mean([x.sum() / y.sum() for x, y in zip(L[0], R)]), rr(L[0], L[1]), rr(A, R), u(A).std() / u(R).std()))
        O['lengths'] = {q['name']: [l[i] for l in L] for i, q in enumerate(te)}
    for kind in ('square', 'flow'):
        if not os.path.exists(f'{a.run}/{kind}.pt'): continue
        net, S, k, n = load(f'{a.run}/{kind}.pt', te[0]['plan'].shape[1], len(te[0]['spk'])); print(kind, 'after', n, 'steps'); X = [S.to(q) for q in te]
        if kind == 'square': hearing('  64 numbers against the full cochleagram', [S.back(x)[1] for x in X], H)
        P = [[S.back(fill(net, kind, q['plan'], x, np.ones((len(x), 2)), q['spk'], s)) for q, x in zip(te, X)] for s in range(2 if kind == 'flow' else 1)]; movement('  both from the plan', [p[0] for p in P[0]], M); hearing('  both from the plan', [p[1] for p in P[0]], H)
        if len(P) > 1: movement('  two versions with each other', [p[0] for p in P[0]], [p[0] for p in P[1]])
        w = lambda x, *h: np.repeat([h], len(x), 0); Z = [S.back(fill(net, kind, q['plan'] * 0, x, w(x, 0, 1), q['spk'])) for q, x in zip(te, X)]; hearing('  hearing from movement, no plan', [p[1] for p in Z], H); Z = [S.back(fill(net, kind, q['plan'] * 0, x, w(x, 1, 0), q['spk'])) for q, x in zip(te, X)]; movement('  movement from hearing, no plan', [p[0] for p in Z], M)
        for s, p in enumerate(P):
            for q, z in zip(te, p): O[(kind, s, q['name'])] = dict(m=z[0], h=z[1].astype('float16'), ed=q['ed'])
    if a.out: pickle.dump(O, open(a.out, 'wb'))
