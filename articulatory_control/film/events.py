"""Segment the 31 items from the sound track: voiced stretches, release burst, VOT, formants."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.audio import *
def runs(b, mn):
    d = np.diff(np.r_[0, b.astype(int), 0]); s = np.where(d == 1)[0]; e = np.where(d == -1)[0]
    return [(a, c) for a, c in zip(s, e) if c - a >= mn]
def autocorr_voicing(y, fs, n):
    """Peak normalized autocorrelation, 70 to 200 Hz, every ms."""
    s = signal.sosfiltfilt(signal.butter(2, [60, 900], 'band', fs=fs, output='sos'), y); d = 4; s = s[::d]; f = fs / d
    w = int(.022 * f); L = np.arange(int(f / 200), int(f / 70)); out = np.zeros(n); f0 = np.zeros(n)
    for i in range(n):
        c = int(i * .001 * f); a = c - w // 2 - L[-1] // 2
        if a < 0 or a + w + L[-1] >= len(s): continue
        x = s[a:a + w]; e = x @ x
        m = np.lib.stride_tricks.sliding_window_view(s[a + L[0]:a + L[-1] + w], w); r = m @ x / np.sqrt(e * (m ** 2).sum(1) + 1e-12)
        k = r.argmax(); out[i] = r[k]; f0[i] = f / L[k]
    return out, f0
def segment():
    y, fs = load(); lo, mid, hi = bands(y, fs); n = len(lo)
    sm = lambda v, k: np.convolve(v, np.ones(k) / k, 'same')
    lo, mid, hi = sm(lo, 8), sm(mid, 5), sm(hi, 3)
    voiced = (lo > -43) & (mid > -58)
    act = runs(sm((np.maximum(mid, lo) > -47).astype(float), 5) > .5, 25)
    # group voiced runs into items by gaps > 0.45 s
    R = [(a, b) for a, b in act if 3000 < a < 45600]; G = [[R[0]]]
    for r in R[1:]:
        (G[-1].append(r) if r[0] - G[-1][-1][1] < 450 else G.append([r]))
    items = []
    for g in G:
        a, b = g[0][0], g[-1][1]; V = runs(voiced[a - 20:b + 20], 30); V = [(p + a - 20, q + a - 20) for p, q in V]
        items.append(dict(start=a, end=b, voiced=V))
    return y, fs, (lo, mid, hi), items
if __name__ == '__main__':
    y, fs, (lo, mid, hi), items = segment(); print(len(items))
    out = []
    for nme, it in zip(ITEMS, items):
        V = it['voiced']; iv = max(range(len(V)), key=lambda i: mid[V[i][0]:V[i][1]].max() + .02 * (V[i][1] - V[i][0])); e = dict(item=nme, voiced=V)
        on, off = V[iv]; e['v_on'] = on; e['v_off'] = off
        if nme.startswith('hə'):
            sch = V[0]; e['schwa'] = sch; c0 = sch[1]
            if iv > 0:      # separate schwa and vowel: a closure between them
                h = hi[c0 + 15:on + 5]; j = np.where(h > h[:max(5, 1)].mean() + 12)[0]; e['burst'] = int(c0 + 15 + j[0]) if len(j) else None
                e['clo'] = c0
                if e['burst']: e['VOT'] = on - e['burst']; e['closure'] = e['burst'] - c0
        m = on + int(.45 * (off - on)); F = [lpc_formants(y, fs, (m + d) * .001) for d in (-20, -10, 0, 10, 20)]
        F = np.array([f[:3] for f in F if len(f) >= 3]); e['F'] = np.median(F, 0).round().tolist() if len(F) else None; e['t_v'] = m
        if 'schwa' in e and nme.startswith('hə'):
            c = (sch[0] + sch[1]) // 2; f = lpc_formants(y, fs, c * .001); e['F_schwa'] = f[:3].round().tolist()
        out.append(e); print(nme, 't', on, off, 'F', e['F'], 'clo', e.get('closure'), 'VOT', e.get('VOT'), 'V', V)
    json.dump(out, open('results/film_events.json', 'w'), default=int, ensure_ascii=False, indent=0)
