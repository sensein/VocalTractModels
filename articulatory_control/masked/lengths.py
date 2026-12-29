"""Lengths of the sounds of a sentence by masked prediction with flow matching: any part may be known (some lengths, the pace), and the rest is filled in together.

    python masked/lengths.py --data shards --out run"""
import argparse, glob, os, pickle, sys
import numpy as np, torch, torch.nn as nn
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); from masked.net import Block, clock, rotary; from masked import data
class Lengths(nn.Module):
    def __init__(s, np_, d=128, h=4, n=3, spk=64): super().__init__(); s.d, s.h = d, h; s.p = nn.Linear(np_, d); s.x = nn.Linear(2, d); s.v = nn.Linear(spk, d); s.g = nn.Linear(2, d); s.t = nn.Sequential(nn.Linear(33, d), nn.GELU(), nn.Linear(d, d)); s.b = nn.ModuleList([Block(d, h) for _ in range(n)]); s.dr = nn.Dropout(.1); s.o = nn.Linear(d, 1); nn.init.zeros_(s.o.weight); nn.init.zeros_(s.o.bias)
    def forward(s, p, x, hid, v, t, g):
        """g: pace of the sentence (standardized mean log length) and whether it is known."""
        c = s.t(clock(t)) + s.v(v) + s.g(g); z = s.dr(s.p(p) + s.x(torch.stack([x, hid], -1))); cs = rotary(z.shape[1], s.d // s.h // 2, z.device, 300.)
        for b in s.b: z = b(z, c, cs)
        return s.o(z)[..., 0]
def train(D, steps=2500, B=24, T=24, seed=0):
    F = [data.features(q['words']) for q in D]; l = [np.log(np.maximum(q['d'], .015)).astype('float32') for q in D]; a = np.concatenate(l); g = np.array([x.mean() for x in l]); st = tuple(float(x) for x in (a.mean(), a.std(), g.mean(), g.std())); torch.manual_seed(seed); rng = np.random.default_rng(seed); net = Lengths(F[0].shape[1], spk=len(D[0]['spk'])); op = torch.optim.AdamW(net.parameters(), 1e-3, weight_decay=.05); run = []
    for n in range(steps):
        for k in op.param_groups: k['lr'] = 1e-3 * min(1, n / 100) * (.03 + .97 * .5 * (1 + np.cos(np.pi * n / steps)))
        P = np.zeros((B, T, F[0].shape[1]), 'float32'); X = np.zeros((B, T), 'float32'); H = np.ones((B, T), 'float32'); ok = np.zeros((B, T), 'float32'); v = np.zeros((B, len(D[0]['spk'])), 'float32'); gg = np.zeros((B, 2), 'float32')
        for b, i in enumerate(rng.integers(0, len(D), B)):
            m = min(T, len(l[i])); P[b, :m] = F[i][:m]; X[b, :m] = (l[i][:m] - st[0]) / st[1]; ok[b, :m] = D[i].get('ok', np.ones(len(l[i])))[:m]; v[b] = D[i]['spk']
            if rng.random() < .5: H[b] = rng.random(T) < rng.uniform(.2, 1)
            if rng.random() < .5: gg[b] = (l[i].mean() - st[2]) / st[3], 1
        P, X, H, ok, v, gg = map(torch.tensor, (P, X, H, ok, v, gg)); t = torch.sigmoid(torch.randn(B)); e = torch.randn_like(X); xt = (1 - t[:, None]) * e + t[:, None] * X; o = net(P, torch.where(H > 0, xt, X), H, v, t, gg); w = H * ok; loss = (w * (o - X + e) ** 2).sum() / w.sum(); op.zero_grad(); loss.backward(); op.step(); run.append(loss.item())
    print('steps', steps, 'loss', np.mean(run[-200:]).round(3)); net.eval(); return net, st
@torch.no_grad()
def draw(net, st, words, v, seed=0, pace=None, n=1, steps=16):
    """Lengths in seconds. pace: standardized mean log length, or None to leave it open. n > 1: average (of the logs) of n versions."""
    f = data.features(words); p = torch.tensor(f)[None].expand(n, -1, -1); z = torch.randn(n, len(f), generator=torch.Generator().manual_seed(seed)); h = torch.ones_like(z); v = torch.tensor(np.asarray(v, 'float32'))[None].expand(n, -1); g = torch.tensor([[0., 0.] if pace is None else [float(pace), 1.]]).expand(n, -1); ts = torch.linspace(0, 1, steps + 1)
    for a, b in zip(ts[:-1], ts[1:]): k = net(p, z, h, v, a.expand(n), g); k = net(p, z + (b - a) / 2 * k, h, v, ((a + b) / 2).expand(n), g); z = z + (b - a) * k
    return np.exp(z.mean(0).numpy() * st[1] + st[0])
if __name__ == '__main__':
    a = argparse.ArgumentParser(); a.add_argument('--data', required=True); a.add_argument('--out', required=True); a.add_argument('--steps', type=int, default=2500); a = a.parse_args(); D = [{k: q[k] for k in ('words', 'd', 'spk', 'ok') if k in q} for f in sorted(glob.glob(a.data + '/*.pkl')) for q in pickle.load(open(f, 'rb'))]; net, st = train(D, a.steps); torch.save(dict(net=net.state_dict(), st=st), a.out + '/lengths.pt')
