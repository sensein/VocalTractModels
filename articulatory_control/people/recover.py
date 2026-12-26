"""Can one person's control parameters be read back from a perturbation session? Simulated talkers with known parameters and noise as
in published data; three designs of similar length. Reported: correlation of true and recovered values, and median error."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from people.talker import *; from multiprocessing import get_context
TR = np.array([[.8, 6.], [1., 8.], [.09, .17], [.03, .3]])
def one(a):
    seed, scale = a; r = np.random.default_rng(seed); v = TR[:, 0] + r.random(4) * (TR[:, 1] - TR[:, 0]); q = Talker(**dict(zip(FIT, v))); p1, p2 = pulse_session(int(160 * scale), seed=seed), pulse_session(int(80 * scale), seed=seed + 1); R1, R2 = ramp_session(*[int(k * scale) for k in (20, 30, 70, 40)]), ramp_session(*[int(k * scale) for k in (10, 15, 35, 20)]); mk = np.zeros(len(R2), bool); mk[1::4] = True
    S = dict(pulses=[(p1, None)], sustained=[(R1, None)], both=[(p2, None), (R2, mk)]); out = {'true': v.tolist()}; pr = (TR.mean(1), (TR[:, 1] - TR[:, 0]) * .6)
    for nm, z in S.items(): ses = [dict(shifts=s, masked=m, Y=run(q, s, m, rng=r)[0]) for s, m in z]; f, _ = fit(ses, prior=pr, starts=2, seed=seed); out[nm] = [f[k] for k in FIT]
    return out
def body(seed):
    """The same test when articulator speed, a property of the body, also differs between people (18 to 45 rad/s)."""
    r = np.random.default_rng(1000 + seed); v = TR[:, 0] + r.random(4) * (TR[:, 1] - TR[:, 0]); w = 18 + 27 * r.random(); q = Talker(**dict(zip(FIT, v)), omega=w); a, b = pulse_session(240, seed=seed), ramp_session(30, 45, 105, 60); m = np.zeros(len(b), bool); m[1::4] = True; ses = [dict(shifts=s, masked=k, Y=run(q, s, k, rng=r)[0]) for s, k in ((a, None), (b, m))]; pr = (TR.mean(1), (TR[:, 1] - TR[:, 0]) * .6)
    return dict(true=v.tolist() + [w], known=list(fit(ses, base=Talker(omega=w), prior=pr, starts=2)[0].values()), assumed=list(fit(ses, prior=pr, starts=2)[0].values()), fitted=list(fit(ses, prior=pr, starts=3, free_body=True)[0].values()))
if __name__ == '__main__':
    R = {}
    with get_context('spawn').Pool(4) as p:
        for sc in (1, 3):
            X = p.map(one, [(i, sc) for i in range(60)], chunksize=3); t = np.array([x['true'] for x in X])
            for nm in ('pulses', 'sustained', 'both'): y = np.array([x[nm] for x in X]); R[f'{nm} x{sc}'] = {k: dict(r=float(np.corrcoef(t[:, j], y[:, j])[0, 1]), err=float(np.median(abs(y[:, j] - t[:, j])))) for j, k in enumerate(FIT)}; print(sc, nm, {k: (round(v['r'], 2), round(v['err'], 3)) for k, v in R[f'{nm} x{sc}'].items()}, flush=True)
        X = p.map(body, range(60), chunksize=3); t = np.array([x['true'] for x in X])
        for nm in ('known', 'assumed', 'fitted'): y = np.array([x[nm] for x in X]); R['speed ' + nm] = {k: dict(r=float(np.corrcoef(t[:, j], y[:, j])[0, 1]), err=float(np.median(abs(y[:, j] - t[:, j]))), bias=float(np.median(y[:, j] - t[:, j]))) for j, k in enumerate((FIT + ('omega',))[:y.shape[1]])}; print('articulator speed', nm, {k: (round(v['r'], 2), round(v['err'], 3)) for k, v in R['speed ' + nm].items()})
    json.dump(R, open('results/recovery.json', 'w'), indent=1)
