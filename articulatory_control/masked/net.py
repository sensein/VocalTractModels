"""One network over plan, movement, and hearing. Parts are hidden and predicted from the rest: hearing from movement (forward), movement from hearing (inverse), everything after a moment (plan ahead), short spans, or everything from the plan. Two losses: "flow" (flow matching, commits to one version) and "square" (squared error, the average).

    python masked/net.py --data shards --out run --kind flow --hours 24 --width 512 --depth 10 --batch 64

Checkpoints go to run/<kind>.pt every ten minutes and at SIGUSR1; a new start continues from there."""
import argparse, glob, os, pickle, signal as sg, sys, time
import numpy as np, torch, torch.nn as nn
K, NM = 64, 14; DEV = 'cuda' if torch.cuda.is_available() else 'cpu'
class Block(nn.Module):
    def __init__(s, d, h): super().__init__(); s.h = h; s.a = nn.LayerNorm(d); s.q = nn.Linear(d, 3 * d); s.o = nn.Linear(d, d); s.b = nn.LayerNorm(d); s.f = nn.Sequential(nn.Linear(d, 3 * d), nn.GELU(), nn.Linear(3 * d, d)); s.t = nn.Linear(d, 2 * d); nn.init.zeros_(s.t.weight); nn.init.zeros_(s.t.bias)
    def forward(s, x, c, cs):
        B, T, D = x.shape; g, u = s.t(c)[:, None].chunk(2, -1); q, k, v = s.q(s.a(x) * (1 + g)).reshape(B, T, 3, s.h, -1).permute(2, 0, 3, 1, 4); r = lambda z: torch.stack([z[..., ::2] * cs[0] - z[..., 1::2] * cs[1], z[..., 1::2] * cs[0] + z[..., ::2] * cs[1]], -1).flatten(-2)
        x = x + s.o(nn.functional.scaled_dot_product_attention(r(q), r(k), v).transpose(1, 2).reshape(B, T, D)); return x + s.f(s.b(x) * (1 + u))
def rotary(T, q, dev, base=1000.): a = torch.arange(T, device=dev)[:, None] * base ** (-torch.arange(q, device=dev) / q); return torch.cos(a), torch.sin(a)
def clock(t): f = 2 ** torch.linspace(0, 8, 16, device=t.device) * np.pi / 8; return torch.cat([torch.sin(t[:, None] * f), torch.cos(t[:, None] * f), t[:, None]], 1)
class Net(nn.Module):
    def __init__(s, np_, d=192, h=6, n=5, spk=64):
        super().__init__(); s.d, s.h = d, h; s.p = nn.Sequential(nn.Linear(np_, d), nn.GELU(), nn.Linear(d, d)); s.m = nn.Linear(NM + 1, d); s.e = nn.Linear(K + 1, d); s.v = nn.Linear(spk, d); s.t = nn.Sequential(nn.Linear(33, d), nn.GELU(), nn.Linear(d, d)); s.c = nn.Conv1d(d, d, 7, padding=3, groups=d); s.b = nn.ModuleList([Block(d, h) for _ in range(n)]); s.n = nn.LayerNorm(d); s.o = nn.Linear(d, NM + K); nn.init.zeros_(s.o.weight); nn.init.zeros_(s.o.bias)
    def forward(s, p, x, hid, v, t):
        """x: movement and hearing, hidden parts replaced by the noisy version; hid: frames x 2 (1 = hidden); v: speaker code; t: from noise (0) to signal (1)."""
        c = s.t(clock(t)) + s.v(v); z = s.p(p) + s.m(torch.cat([x[..., :NM], hid[..., :1]], -1)) + s.e(torch.cat([x[..., NM:], hid[..., 1:]], -1)); z = z + s.c(z.transpose(1, 2)).transpose(1, 2); cs = rotary(z.shape[1], s.d // s.h // 2, z.device)
        for b in s.b: z = b(z, c, cs)
        return s.o(s.n(z))
def hide(T, rng):
    """Which frames are hidden, for movement and for hearing."""
    h = np.zeros((T, 2), 'float32'); u = rng.random()
    if u < .2: h[:, 1] = 1
    elif u < .35: h[:, 0] = 1
    elif u < .55: h[rng.integers(5, T - 5):] = 1
    elif u < .75: h[:] = 1
    else:
        for j in (0, 1) if rng.random() < .5 else (slice(None),):
            for _ in range(rng.integers(1, 4)): n = int(np.exp(rng.uniform(np.log(5), np.log(100)))); a = rng.integers(0, max(1, T - n)); h[a:a + n, j] = 1
    return h
def wide(h): return torch.cat([h[..., :1].expand(-1, -1, NM), h[..., 1:].expand(-1, -1, K)], -1)
class Scale:
    """Hearing as 64 numbers (principal components of ten steps x 48 bands), and all streams near unit size."""
    def __init__(s, D):
        H = np.concatenate([q['h'] for q in D[:400]]).astype('float32'); s.hm = H.mean(0); w, V = np.linalg.eigh(np.cov((H[::3] - s.hm).T)); s.V = V[:, ::-1][:, :K].astype('float32'); w0 = w[::-1][:K]; s.kept = float(w0.sum() / w.sum()); s.hs = (w0 ** .35).astype('float32'); s.hs *= np.sqrt((w0 / s.hs ** 2).mean()); M = np.concatenate([q['m'] for q in D[:400]]); s.mm, s.ms = M.mean(0), M.std(0)
    def to(s, q): return np.concatenate([(q['m'] - s.mm) / s.ms, ((q['h'].astype('float32') - s.hm) @ s.V) / s.hs], 1).astype('float32')
    def back(s, x): return x[..., :NM] * s.ms + s.mm, (x[..., NM:] * s.hs) @ s.V.T + s.hm
def step(net, kind, P, X, H, ok, v):
    B = len(X); hx = wide(H)
    if kind == 'flow': t = torch.sigmoid(torch.randn(B, device=X.device)); e = torch.randn_like(X); xt = (1 - t[:, None, None]) * e + t[:, None, None] * X; y = X - e
    else: t = torch.ones(B, device=X.device); xt = torch.zeros_like(X); y = X
    o = net(P, torch.where(hx > 0, xt, X), H, v, t); w = hx * ok[..., None] * torch.cat([torch.full((NM,), K / NM), torch.ones(K)]).to(X.device); return (w * (o - y) ** 2).sum() / w.sum().clamp(min=1)
def batch(D, W, B, T, rng):
    P = np.zeros((B, T, D[0]['plan'].shape[1]), 'float32'); X = np.zeros((B, T, NM + K), 'float32'); H = np.zeros((B, T, 2), 'float32'); ok = np.zeros((B, T), 'float32'); v = np.zeros((B, len(D[0]['spk'])), 'float32')
    for b, i in enumerate(rng.choice(len(D), B, p=W)): q = D[i]; L = len(q['x']); a = rng.integers(0, max(1, L - T + 1)); m = min(T, L - a); P[b, :m] = q['plan'][a:a + m]; X[b, :m] = q['x'][a:a + m]; H[b] = hide(T, rng); ok[b, :m] = 1; v[b] = q['spk']
    if rng.random() < .1: P[:B // 2] = 0          # sometimes without a plan
    return [torch.tensor(a).to(DEV, non_blocking=True) for a in (P, X, H, ok, v)]
@torch.no_grad()
def fill(net, kind, plan, x, hid, v, seed=0, steps=20):
    """The hidden parts of one sentence. plan: frames x features, x: standardized streams, hid: frames x 2, v: speaker code."""
    net.eval(); dev = next(net.parameters()).device; p, x, h, v = (torch.tensor(np.asarray(a, 'float32'), device=dev)[None] for a in (plan, x, hid, v)); hx = wide(h)
    if kind != 'flow': o = net(p, torch.where(hx > 0, torch.zeros_like(x), x), h, v, torch.ones(1, device=dev)); return torch.where(hx > 0, o, x)[0].cpu().numpy()
    z = torch.randn(x.shape, generator=torch.Generator().manual_seed(seed)).to(dev); ts = torch.linspace(0, 1, steps + 1, device=dev)
    for a, b in zip(ts[:-1], ts[1:]): k = net(p, torch.where(hx > 0, z, x), h, v, a[None]); k = net(p, torch.where(hx > 0, z + (b - a) / 2 * k, x), h, v, ((a + b) / 2)[None]); z = z + (b - a) * k
    return torch.where(hx > 0, z, x)[0].cpu().numpy()
def main():
    a = argparse.ArgumentParser(); a.add_argument('--data', required=True); a.add_argument('--out', required=True); a.add_argument('--kind', default='flow'); a.add_argument('--hours', type=float, default=1.)
    for k, x in (('width', 192), ('depth', 5), ('heads', 6), ('batch', 16), ('frames', 160), ('steps', 100000), ('seed', 0)): a.add_argument('--' + k, type=int, default=x)
    a = a.parse_args(); os.makedirs(a.out, exist_ok=True); F = sorted(glob.glob(a.data + '/*.pkl')); rng = np.random.default_rng(a.seed); path = f'{a.out}/{a.kind}.pt'; old = torch.load(path, map_location=DEV, weights_only=False) if os.path.exists(path) else None; D = []; S = None
    for f in F:          # one file at a time, hearing kept as 64 numbers
        d = pickle.load(open(f, 'rb')); d = [q for q in d if len(q['m']) >= 20 and np.isfinite(q['m']).all()]
        if S is None:
            S = Scale(d)
            if old: S.__dict__.update(old['scale'])
        for q in d: q['x'] = S.to(q).astype('float16'); del q['h'], q['m']
        D += d
    torch.manual_seed(a.seed); net = Net(D[0]['plan'].shape[1], a.width, a.heads, a.depth, len(D[0]['spk'])).to(DEV); op = torch.optim.AdamW(net.parameters(), 1e-3, weight_decay=.02, betas=(.9, .98)); avg = {k: v.clone() for k, v in net.state_dict().items()}; n = 0; stop = [False]; sg.signal(sg.SIGUSR1, lambda *_: stop.__setitem__(0, True))
    if old: net.load_state_dict(old['net']); op.load_state_dict(old['op']); avg, n = old['avg'], old['n']; print('goes on from step', n)
    W = np.array([len(q['x']) for q in D], float); W /= W.sum()
    def save(): torch.save(dict(net=net.state_dict(), op=op.state_dict(), avg=avg, n=n, scale=S.__dict__, args=vars(a)), path + '.new'); os.replace(path + '.new', path)
    print(len(D), 'items,', round(sum(len(q['x']) for q in D) / 360000, 2), 'h, hearing kept', round(S.kept, 3), 'parameters', sum(p.numel() for p in net.parameters()), DEV, flush=True); t0 = last = time.time(); R = []
    while n < a.steps and time.time() - t0 < 3600 * a.hours and not stop[0]:
        for g in op.param_groups: g['lr'] = 1e-3 * min(1, n / 500) * (.03 + .97 * .5 * (1 + np.cos(np.pi * n / a.steps)))
        with torch.autocast(DEV, torch.bfloat16, enabled=DEV == 'cuda'): l = step(net, a.kind, *batch(D, W, a.batch, a.frames, rng))
        op.zero_grad(); l.backward(); nn.utils.clip_grad_norm_(net.parameters(), 1.); op.step(); n += 1; R.append(l.item()); c = min(.9995, n / (n + 50))
        with torch.no_grad():
            for k, z in net.state_dict().items(): avg[k].mul_(c).add_(z, alpha=1 - c)
        if n % 200 == 0: print(n, round(time.time() - t0), 's loss', round(float(np.mean(R[-200:])), 4), flush=True)
        if time.time() - last > 600: save(); last = time.time()
    save(); print('stopped at', n); sys.exit(3 if n < a.steps else 0)          # 3: not done, the job script queues it again
if __name__ == '__main__': main()
