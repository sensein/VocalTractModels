"""New sentences from the plan alone: lengths, then movement and hearing together.

    python masked/say.py --data test.pkl --run run --out said.pkl"""
import argparse, os, pickle, sys
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from masked import data; from masked.net import fill, NM, K; from masked.lengths import Lengths, draw; from masked.test import load
def say(net, S, kind, ln, st, words, v, seed=0, pace=None, average=False):
    """average: mean of 24 drawn lengths, as a squared error would give. Returns movement, cochleagram, and edges."""
    d = draw(ln, st, words, v, seed, pace, 24 if average else 1); ed = .08 + np.r_[0, np.cumsum(d)]; n = int((ed[-1] + .1) * 100); m, h = S.back(fill(net, kind, data.plan(words, ed, n), np.zeros((n, NM + K)), np.ones((n, 2)), v, seed)); return dict(m=m, h=h.astype('float16'), ed=ed)
if __name__ == '__main__':
    a = argparse.ArgumentParser(); [a.add_argument('--' + k, required=True) for k in ('data', 'run', 'out')]; a = a.parse_args(); torch.set_num_threads(4); D = pickle.load(open(a.data, 'rb')); te = [q for q in D if q['spk'][0] == 1] if len(D[0]['spk']) == 2 else D; c = torch.load(a.run + '/lengths.pt', weights_only=False); ln = Lengths(c['net']['p.weight'].shape[1], spk=len(te[0]['spk'])); ln.load_state_dict(c['net']); ln.eval(); O = {}
    for kind in ('square', 'flow'):
        net, S, _, _ = load(f'{a.run}/{kind}.pt', te[0]['plan'].shape[1], len(te[0]['spk']))
        for s in range(2 if kind == 'flow' else 1):
            for q in te: O[(kind, s, q['name'])] = say(net, S, kind, ln, c['st'], q['words'], q['spk'], s, average=kind == 'square')
    pickle.dump(O, open(a.out, 'wb')); print(len(O))
