"""Published single-trial data: 131 sessions with unexpected F1 shifts (Hantzsch, Parrell, and Niziolek, 2022, eLife 11:e73694;
byTrial_4_23_21.csv from github.com/blab-lab/postMan, MIT license), read from data/public/.

Compensation: F1 150 to 250 ms into the shifted vowel. One-shot adaptation: F1 in the first 100 ms of the next vowel, before feedback
can act. Questions: do people differ reliably; does learning follow the feedback command (DIVA) or only the error (state space); and
does the learning rate from one trial agree with rates from sustained shifts?"""
import sys, pathlib, csv, json, math, collections; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from people.talker import *; from scipy.optimize import brentq
def load(p='data/public/byTrial_4_23_21.csv'):
    S = collections.defaultdict(list)
    for x in csv.DictReader(open(p)):
        v = [float(x[k]) for k in ('OSTrial', 'shiftMag', 'compensation', 'oneShot')]
        if x['participant'] not in ('OA14', 'HOC8') and all(map(math.isfinite, v)): S[x['exp'], x['group'], x['participant']].append(v)
    return {k: np.array(sorted(v)) for k, v in S.items() if len(v) >= 20 and len({np.sign(z[1]) for z in v}) == 2}
slope = lambda p, y: -np.polyfit(p, y, 1)[0]; rsd = lambda p, y: y - np.polyval(np.polyfit(p, y, 1), p)
def coupling(v):
    """Correlation of compensation with F1 on the next trial, shift removed, and the same between that trial and the next shifted
    one when they are also adjacent. The second pair can share slow drift but not learning."""
    c, o = rsd(v[:, 1], v[:, 2]), rsd(v[:, 1], v[:, 3]); c, o = c / c.std(), o / o.std(); m = v[1:, 0] - 1 - v[:-1, 0] == 1; return (c * o).mean(), ((o[:-1] * c[1:])[m].mean() if m.sum() >= 5 else np.nan)
if __name__ == '__main__':
    S = load(); G = np.array([[slope(v[:, 1], v[:, 2]), slope(v[:, 1], v[:, 3])] for v in S.values()]); n = len(G); R = dict(sessions=n, people=len({k[2] for k in S}), trials=int(sum(map(len, S.values()))))
    se = G.std(0, ddof=1) / n ** .5; R.update(compensation=G[:, 0].mean(), compensation_se=se[0], one_shot=G[:, 1].mean(), one_shot_se=se[1], positive=float((G[:, 0] > 0).mean()), across_people_r=np.corrcoef(G.T)[0, 1])
    rng = np.random.default_rng(0); H = []
    for _ in range(100):
        a = []
        for v in S.values(): u = np.where(v[:, 1] > 0)[0]; d = np.where(v[:, 1] < 0)[0]; h = np.zeros(len(v), bool); h[rng.permutation(u)[:len(u) // 2]] = h[rng.permutation(d)[:len(d) // 2]] = True; a.append([slope(v[h, 1], v[h, 2]), slope(v[~h, 1], v[~h, 2]), slope(v[h, 1], v[h, 3]), slope(v[~h, 1], v[~h, 3])])
        a = np.array(a); H.append([np.corrcoef(a[:, 0], a[:, 1])[0, 1], np.corrcoef(a[:, 2], a[:, 3])[0, 1]])
    r = np.mean(H, 0); R['split_half_full_length'] = (2 * r / (1 + r)).tolist(); two = collections.defaultdict(list)
    for (k, g) in zip(S, G): two[k[2]].append(g)
    pr = np.array([[a[0][0], a[1][0], a[0][1], a[1][1]] for a in two.values() if len(a) == 2]); R['normal_vs_noisy_r'] = [np.corrcoef(pr[:, 0], pr[:, 1])[0, 1], np.corrcoef(pr[:, 2], pr[:, 3])[0, 1], len(pr)]
    T = np.array([coupling(v) for v in S.values()]); T = T[np.isfinite(T[:, 1])]; d = T[:, 0] - T[:, 1]; R['trial_r_learning_pair'], R['trial_r_drift_pair'] = T.mean(0).tolist(); R['difference'] = [d.mean(), d.std(ddof=1) / len(d) ** .5, len(d)]
    q = Talker(); gA = brentq(lambda g: -kernels(q._replace(gA=g))[0][30:50].mean() - R['compensation'], .01, 10); q = q._replace(gA=gA); yP, yX, fP, fX = kernels(q); lam = R['one_shot'] / -fP / yX[:20].mean(); R['model'] = dict(gA=gA, learning_rate=lam, learning_rate_se=lam * float(np.hypot(se[1] / G[:, 1].mean(), se[0] / G[:, 0].mean())), sustained_studies=[.09, .10, .08, .07])
    L = []
    for lk in (2, 4, 8):                                              # how far the learning rate depends on what these data do not fix
        for gS in (0, 2, 4, 8):
            for tA in (.10, .12, .14): z = Talker(leak=lk, gS=gS, tauA=tA); z = z._replace(gA=brentq(lambda g: -kernels(z._replace(gA=g))[0][30:50].mean() - R['compensation'], .01, 30)); a, b, c, _ = kernels(z); L.append(R['one_shot'] / -c / b[:20].mean())
    R['model']['learning_rate_range'] = [min(L), max(L)]
    sd = np.mean([[rsd(v[:, 1], v[:, 2]).std(), rsd(v[:, 1], v[:, 3]).std()] for v in S.values()], 0) / np.mean([abs(v[:, 1]).mean() for v in S.values()]) * .25; R['residual_sd_relative'] = sd.tolist()
    print(json.dumps(R, indent=1, default=float)); json.dump(R, open('results/public_data.json', 'w'), indent=1, default=float)
