"""Collects the film's traces, the sound's features, and the model's activations into the files that the page reads, on one clock.

    python tools/export.py [--film DIR] [--model DIR] [--inputs DIR]

--film    the dataset satrajit/ken-stevens-xray-film (KNS_X-ray_Film.mp4 and annotations/)
--model   the folder articulatory_control of this repository (only results/*.json is read)
--inputs  model output as time series: muscles.pkl, voice.pkl, opt_*.pkl, fit_film.pkl, mc_*.pkl (whatever is there)

The clock is the time of the sound track. The picture of this copy drifts against the sound, so every frame time is moved by the
delay measured for its item or sentence: sound time = frame / 30.00517 + sound_minus_picture_s.
Writes data/film.json (signals, events, model) and data/outlines.json (one record per film frame). Neither holds the picture or the sound."""
import argparse, csv, gzip, json, pathlib, pickle, subprocess, datetime, collections
import numpy as np
from scipy import signal
from scipy.linalg import solve_toeplitz

FPS, DT, PX = 30.00517, .005, 28.
HERE = pathlib.Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
S = '/mnt/project-files/'
ap.add_argument('--film', default=S + 'ken-stevens-film/dataset'); ap.add_argument('--model', default=S + 'articulatory-control'); ap.add_argument('--inputs', default=S + 'film-viewer/inputs')
ap.add_argument('--out', default=str(HERE / 'data')); a = ap.parse_args()
FILM, MODEL, INP, OUT = map(pathlib.Path, (a.film, a.model, a.inputs, a.out)); OUT.mkdir(exist_ok=True)
rows = lambda n: list(csv.DictReader(open(FILM / 'annotations' / n, encoding='utf-8')))
num = lambda s: float(s) if s not in ('', None) else None
LAG_SENT = {1: -.018, 2: -.050}                                   # from the dataset's README
TEXT = {1: 'Why did Ken set the soggy net on top of his deck?', 2: 'I have put blood on her two clean yellow shoes.'}

# ---------------------------------------------------------------- sound
def load_sound(fs=11025):
    raw = subprocess.run(['ffmpeg', '-v', 'error', '-i', str(FILM / 'KNS_X-ray_Film.mp4'), '-vn', '-ac', '1', '-ar', str(fs), '-f', 'f32le', '-'], capture_output=True, check=True).stdout
    return np.frombuffer(raw, 'f4').astype(float), fs
Y, FS = load_sound()

def peaks(t, win=.025, order=12):
    """Resonances (Hz) and bandwidths at time t by linear prediction (autocorrelation), as in articulatory_control/film/audio.py."""
    z = signal.resample(Y[max(0, int((t - win) * FS)):int((t + win) * FS)], int(2 * win * 10000)); z = signal.lfilter([1, -.95], 1, z); m = len(z) // 2; h = int(win * 5000)
    s = z[m - h:m + h] * np.hamming(2 * h); r = np.correlate(s, s, 'full')[len(s) - 1:][:order + 1]; r[0] = r[0] * 1.0001 + 1e-12
    q = np.roots(np.r_[1, -solve_toeplitz(r[:-1], r[1:])]); q = q[q.imag > 0]; f = np.angle(q) * 10000 / 2 / np.pi; b = -np.log(np.abs(q)) * 10000 / np.pi; k = (f > 180) & (f < 4200) & (b < 700); o = np.argsort(f[k]); return f[k][o], b[k][o]

def formant_track(T):
    """F1 to F3 along one voiced stretch: the smoothest path through the resonances of each moment that stays in the range of an adult male voice."""
    from itertools import combinations
    C = []
    for t in T:
        c = []
        for order in (12, 14, 10):
            f, b = peaks(t, order=order)
            for i in combinations(range(len(f)), 3):
                q = f[list(i)]
                if 200 < q[0] < 950 and 650 < q[1] < 2500 and 1500 < q[2] < 3400 and q[1] - q[0] > 150 and q[2] - q[1] > 200:
                    inner = [j for j in range(i[0], i[2]) if j not in i]; c.append((q, .0012 * b[list(i)].sum() + .5 * sum(b[j] < 250 for j in inner) + .6 * sum(b[j] < 250 for j in range(i[0])) + .15 * (order != 12)))
        C.append(c)
    ok = [i for i, c in enumerate(C) if c]; F = np.full((len(T), 3), np.nan)
    if not ok: return F
    cost = [np.array([x[1] for x in C[ok[0]]])]; back = []
    for p_, i in zip(ok, ok[1:]):
        A = np.log([x[0] for x in C[p_]]); B = np.log([x[0] for x in C[i]]); J = np.minimum(abs(B[:, None] - A[None]) * [6, 8, 8], 1.5).sum(2) / np.sqrt(i - p_) + cost[-1][None]; back.append(J.argmin(1)); cost.append(J.min(1) + [x[1] for x in C[i]])
    k = int(cost[-1].argmin())
    for n in range(len(ok) - 1, -1, -1): F[ok[n]] = C[ok[n]][k][0]; k = back[n - 1][k] if n else k
    J = np.abs(np.diff(np.log(F), axis=0)); F[:-1][J > .10] = np.nan                     # a jump of 10% within 5 ms is a change of peak, not a movement
    for j in range(3): F[:, j] = [np.nanmedian(F[max(0, i - 2):i + 3, j]) if np.isfinite(F[i, j]) else np.nan for i in range(len(F))]
    return F

def f0_track(t0, t1):
    """F0 every 5 ms by normalized autocorrelation with a best path over lag, as in articulatory_control/film/sentences.py. Returns F0 and the strength of periodicity."""
    s = signal.sosfiltfilt(signal.butter(2, [60, 900], 'band', fs=FS, output='sos'), Y); t = np.arange(t0, t1, DT); L = np.arange(int(FS / 190), int(FS / 65)); w = int(.030 * FS); C = np.zeros((len(t), len(L)))
    for i, q in enumerate(t):
        c = int(q * FS); x = s[c - w // 2:c - w // 2 + w + L[-1]]; m = np.lib.stride_tricks.sliding_window_view(x[L[0]:], w)[:len(L)]; C[i] = m @ x[:w] / np.sqrt((x[:w] @ x[:w]) * (m ** 2).sum(1) + 1e-10)
    v = C.max(1); lf = np.log(FS / L); D = np.zeros_like(C); B = np.zeros(C.shape, int); D[0] = C[0]; pen = np.minimum(900 * (lf[:, None] - lf[None]) ** 2, 1.5)
    for i in range(1, len(t)): g = max(v[i], 0) ** 2; q = D[i - 1][None] - pen * (.3 + g); B[i] = q.argmax(1); D[i] = C[i] * g + .06 * lf * g + q[np.arange(len(L)), B[i]]
    p = np.zeros(len(t), int); p[-1] = D[-1].argmax()
    for i in range(len(t) - 1, 0, -1): p[i - 1] = B[i, p[i]]
    f = FS / L[p]
    for i in range(len(t)):                                      # parabola through the peak, since one lag is about 1.5 Hz here
        j = p[i]
        if 0 < j < len(L) - 1: y0, y1, y2 = C[i, j - 1:j + 2]; d = y0 - 2 * y1 + y2; f[i] = FS / (L[j] + np.clip(.5 * (y0 - y2) / d, -.5, .5)) if d < 0 else f[i]
    return t, signal.medfilt(f, 5), v

def rms_db(t, w=.010):
    n = int(w * FS) // 2 * 2; e = np.convolve(Y ** 2, np.hanning(n) / np.hanning(n).sum(), 'same'); return 10 * np.log10(np.interp(t, np.arange(len(e)) / FS, e) + 1e-12)
TOP = rms_db(np.arange(3.4, 56, DT)).max()

# ---------------------------------------------------------------- tables
EV = collections.defaultdict(list); [EV[e['utterance']].append(e) for e in rows('events.csv')]
SEG = collections.defaultdict(list); [SEG[int(r['sentence'])].append(r) for r in rows('sentence_segments.csv')]
TR = {int(r['frame']): r for r in rows('tracks.csv')}
MOVE = ['jaw_opening_cm', 'lip_gap_cm', 'upper_lip_front_cm', 'lower_lip_front_cm', 'tongue_body_x_cm', 'tongue_body_y_cm', 'tongue_tip_x_cm', 'tongue_tip_y_cm', 'larynx_height_cm', 'velum_port_cm']
ITEMS = rows('items.csv')

def plan():
    U = []
    for i, r in enumerate(ITEMS):
        e = [float(q['time_s']) for q in EV[f'item {i + 1}'] if q['time_s'] and q['source'] == 'sound']; U.append(dict(id=f'item{i + 1}', key=f'item {i + 1}', name=r['item'], kind='item', lag=float(r['sound_minus_picture_s']), s0=min(e), s1=max(e)))
    for n in (1, 2): U.append(dict(id=f'sentence{n}', key=f'sentence {n}', name=TEXT[n], kind='sentence', lag=LAG_SENT[n], s0=float(SEG[n][0]['start_s']), s1=float(SEG[n][-1]['end_s'])))
    for k, u in enumerate(U):                                    # a margin on both sides that never reaches the neighbor
        lo = (U[k - 1]['s1'] + u['s0']) / 2 if k else 0; hi = (U[k + 1]['s0'] + u['s1']) / 2 if k + 1 < len(U) else 57.9; u['t0'] = round(max(u['s0'] - .30, lo), 3); u['t1'] = round(min(u['s1'] + .30, hi), 3)
    return U

r_ = lambda v, d=3: [None if x is None or not np.isfinite(x) else round(float(x), d) for x in v]
CUE = dict(V='V', G='G', Sc='Sc', Sr='Sr', Fc='Fc', Fr='Fr', Nc='Nc', Nr='Nr')

def utterance(u):
    f0, f1 = int(np.ceil((u['t0'] - u['lag']) * FPS)), int(np.floor((u['t1'] - u['lag']) * FPS)); fr = [f for f in range(f0, f1 + 1) if f in TR]
    out = {k: u[k] for k in ('id', 'name', 'kind', 'lag', 't0', 't1')}; out['frames'] = [fr[0], fr[-1]]
    out['move'] = {k: r_([num(TR[f][k]) for f in fr]) for k in MOVE}; out['touch'] = ''.join({'': '-', 'back': 'b', 'front': 'f', 'both': 'x'}[TR[f]['closure_from_sound']] for f in fr)
    t, f, v = f0_track(u['t0'], u['t1']); db = rms_db(t); floor = np.percentile(rms_db(np.arange(u['t0'], u['t1'], DT)), 5); voiced = ((v > .6) | (v > .3) & (db > TOP - 25)) & (db > max(floor + 8, TOP - 40)) & (t > u['s0'] - .02) & (t < u['s1'] + .06); voiced = signal.medfilt(voiced.astype(float), 5) > .5
    out['_v'] = (t, voiced)
    out['sound'] = dict(t0=round(float(t[0]), 4), dt=DT, F0=r_(np.where(voiced & (v > .4), f, np.nan), 1), level=r_(db - TOP, 1))
    ev = []
    for e in EV[u['key']]:
        if e['time_s']: ev.append(dict(t=num(e['time_s']), a=num(e['earliest_s']), b=num(e['latest_s']), cue=CUE.get(e['cue'], ''), event=e['event'], phone=e['phone'], src=e['source'], conf=e['confidence']))
    out['events'] = sorted(ev, key=lambda e: e['t'])
    if u['kind'] == 'sentence': out['phones'] = [dict(p=r['phone'], a=float(r['start_s']), b=float(r['end_s']), est=int(r['start_marked_by'] == 'estimate')) for r in SEG[int(u['id'][-1])]]
    return out

def item_phones(u):
    """Phones of an item, bounded by its marked events. The first consonant /h/ has no mark of its own."""
    n = u['name'].replace("'", ''); E = collections.defaultdict(list); [E[e['event']].append(e['t']) for e in u['events'] if e['src'] == 'sound']; clo = sorted(E['closure'] + E['nasal closure'] + E['constriction']); rel = sorted(E['release'] + E['nasal release']); on = sorted(E['voicing onset']); vo = sorted(E['vowel onset']); off = max(E['voicing offset'] or [u['t1'] - .3]); P = []
    if n == 'iɑ': return [dict(p='i ɑ', a=on[0], b=off, est=1)]
    s = on[0]
    if n[0] == 'h': P.append(dict(p='h', a=s - .06, b=s, est=1))
    seq = n[1:] if n[0] == 'h' else n; c = [k for k, ch in enumerate(seq) if ch in 'ptkbdgnsz']; t = s
    for k, ch in enumerate(seq):
        if ch in 'ptkbdgnsz':
            q = [x for x in clo if x > t - .001]
            if not q: P.append(dict(p=ch, a=t, b=off, est=1)); continue
            t = q[0]
            if P: P[-1]['b'] = t
            nx = [x for x in rel if x > t]; r = nx[0] if nx else None; vs = [x for x in vo if x > t]; end = vs[0] if vs and k < len(seq) - 1 else None
            if ch in 'szn': e_ = end or (r if r and r < off + .3 else off); P.append(dict(p=ch, a=t, b=e_, est=0)); t = e_
            else:
                P.append(dict(p=ch, a=t, b=r or off, est=0)); t = r or off
                if end and end - t > .005: P.append(dict(p=ch + '+', a=t, b=end, est=0)); t = end
        else: P.append(dict(p=ch, a=t, b=off, est=0))
    return [p for p in P if p['b'] > p['a']]

# ---------------------------------------------------------------- model output
def pick(n):
    p = INP / n
    if not p.exists(): return None
    with open(p, 'rb') as f: return pickle.load(f)
TJ = ['GGp', 'GGa', 'SG', 'HG', 'MH', 'SL', 'IL', 'TV', 'JC', 'JO']; FACE = ['OOP', 'OOS', 'OOI', 'MEN', 'LLS', 'DLI', 'RB']
ART = ['JA', 'TBx', 'TBy', 'TTx', 'TTy', 'UL', 'LL', 'LP', 'VEL', 'LH']
def starts():
    """Start of every model run on the sound's clock, as defined in articulatory_control/film/fit_controller.py and sentences.py."""
    E = json.load(open(MODEL / 'results/film_events.json')); T = {}
    for i, e in enumerate(E[:26]): n = e['item'].replace("'", ''); T[f'item{i + 1}'] = ((e['v_on'] - 150) if n[1] != 'ə' else (e.get('schwa', [e['v_on']])[0] - 120)) * .001
    G = json.load(open(MODEL / 'results/sentence_segments.json')); T.update({f'sentence{n}': [q[2] for q in G if q[0] == n][0] - .12 for n in (1, 2)}); return T
def table(A, names, scale=1, d=3): A = np.asarray(A) * scale; return {n: r_(A[:, i], d) for i, n in enumerate(names)}
def film_units(x):
    """Model coordinates to the units of tracks.csv where they mean the same thing (lip gap from the jaw and both lips)."""
    x = np.asarray(x); return dict(jaw_opening_cm=r_(x[:, 0]), lip_gap_cm=r_(x[:, 0] - x[:, 6] - x[:, 5] + .35 + LIP0), tongue_body_x_cm=r_(x[:, 1]), tongue_body_y_cm=r_(x[:, 2]), larynx_height_cm=r_(x[:, 9]))
def same_lips(o, u):
    """False when a fit was made to a different lip tracing than the one in tracks.csv, so the two should not be drawn together."""
    x = np.asarray(o['film']); t = float(o['t0']) + np.arange(len(x)) * DT; f = np.arange(len(u['move']['lip_gap_cm'])) / FPS + u['frames'][0] / FPS + u['lag']; g = np.interp(t, f, u['move']['lip_gap_cm']); w = slice(10, o['vend']); return abs(np.median((x[:, 0] - x[:, 6] - x[:, 5] + .35 + LIP0 - g)[w])) < .05
def lip0():
    p = MODEL / 'film/fit_geometry.py'; import re; m = re.search(r'LIP0\s*=\s*([-\d.]+)', p.read_text()) if p.exists() else None; return float(m.group(1)) if m else 0.
LIP0 = lip0()

def add_model(U):
    T = starts(); used = []; other = []; put = lambda i, k, d: U[i].setdefault('model', {}).__setitem__(k, d); idx = {u['id']: n for n, u in enumerate(U)}; ids = [f'item{i + 1}' for i in range(26)] + ['sentence1', 'sentence2']
    q = pick('muscles.pkl')
    if q:
        used.append('muscles.pkl')
        for i, (d, A, Q) in zip(ids, list(zip(q['items'], q['A'], q['Q'])) + list(zip(q['sent'], q['As'], q['Qs']))): n = d['end']; put(idx[i], 'inverse', dict(t0=round(T[i], 4), dt=DT, act=table(100 * np.asarray(A)[:n], TJ, d=1), move={k: r_(np.asarray(Q)[:n, j]) for j, k in ((0, 'jaw_opening_cm'), (1, 'tongue_body_x_cm'), (2, 'tongue_body_y_cm'))}))
    q = pick('voice.pkl'); opt = {}
    for k in range(3): [opt.__setitem__(o['name'], o) for o in (pick(f'opt_items_{k}.pkl') or [])]
    for k in (0, 1): o = pick(f'opt_sent{k}_film.pkl'); opt.update({f'sentence {k + 1}': o} if o else {})
    nm = {u['name']: u['id'] for u in U[:31]}; nm.update({'sentence 1': 'sentence1', 'sentence 2': 'sentence2'})
    if opt:
        used.append('opt_*.pkl')
        for n, o in opt.items():
            w = min(o['vend'] + 6, len(o['x'])); mv = film_units(o['x'][:w])
            if not same_lips(o, U[idx[nm[n]]]): mv.pop('lip_gap_cm'); other.append(n)
            put(idx[nm[n]], 'whole', dict(t0=round(float(o['t0']), 4), dt=DT, move=mv, F=table(o['F'][:w], ['F1', 'F2', 'F3'], d=0), oral=r_(o['p'][:w], 2)))
    if q:
        used.append('voice.pkl')
        for k, o in enumerate(q['O']): w = min(o['vend'] + 2, o['T']); ok = np.asarray(o['ok'][:w], bool); z = lambda v: np.where(ok, np.asarray(v)[:w], np.nan); t0 = float(opt[o['name']]['t0']) if o['name'] in opt else T[nm[o['name']]]; put(idx[nm[o['name']]], 'voice', dict(t0=round(t0, 4), dt=DT, ps=r_(q['ps'][k][:w], 2), ct=r_(100 * q['ct'][k][:w], 1), F0=r_(z(q['f0'][k]), 1), read=''.join('1' if x else '0' for x in ok)))
    q = pick('fit_film.pkl')
    if q:
        used.append('fit_film.pkl')
        for n, o in q.items(): w = min(o['vend'] + 6, len(o['x'])); put(idx[nm[n]], 'diva_position', dict(t0=round(float(o['t0']), 4), dt=DT, move=film_units(o['x'][:w]), F=table(np.exp(o['F'][:w]) if np.nanmax(o['F']) < 20 else o['F'][:w], ['F1', 'F2', 'F3'], d=0)))
    n = 0
    for i in range(26):
        o = pick(f'mc_{i}.pkl')
        if o: w = min(o['vend'] + 6, len(o['x'])); n += 1; put(i, 'diva_muscle', dict(t0=round(T[f'item{i + 1}'], 4), dt=DT, act=table(100 * np.asarray(o['act'])[:w], TJ + FACE, d=1), move=film_units(o['x'][:w]), F=table(np.exp(o['F'][:w]) if np.nanmax(o['F']) < 20 else o['F'][:w], ['F1', 'F2', 'F3'], d=0)))
    if n: used.append(f'mc_*.pkl ({n})')
    if other: print(len(other), 'fits of the whole path used a newer lip tracing than tracks.csv; their lip opening is left out until the two agree')
    return used

# ---------------------------------------------------------------- outlines
ORDER = ['tongue', 'lips_and_chin', 'velum', 'hard_palate', 'rear_pharyngeal_wall', 'epiglottis', 'larynx', 'glottis', 'jaw']
def thin(P, eps=.35):
    """Fewest points that keep a line within eps pixels (Douglas and Peucker)."""
    keep = np.zeros(len(P), bool); keep[[0, -1]] = True; st = [(0, len(P) - 1)]
    while st:
        i, j = st.pop()
        if j - i < 2: continue
        d = P[j] - P[i]; L = np.hypot(*d); q = P[i + 1:j] - P[i]; e = abs(d[0] * q[:, 1] - d[1] * q[:, 0]) / L if L > 1e-6 else np.hypot(*q.T); k = e.argmax()
        if e[k] > eps: k += i + 1; keep[k] = True; st += [(i, k), (k, j)]
    return P[keep]
def outlines(need):
    G = collections.OrderedDict()
    with gzip.open(FILM / 'annotations/outline.csv.gz', 'rt') as f:
        for r in csv.DictReader(f):
            k = int(r['frame'])
            if k in need: G.setdefault(k, collections.OrderedDict()).setdefault((r['structure'], r['part']), []).append((float(r['x_px']), float(r['y_px']), int(r['seen'])))
    R = []; tip = {}; pal = {}
    for k in sorted(G):
        L = []
        for (s, _), P in G[k].items():
            P = np.array(P); i = 0
            if s == 'tongue' and _ == '1': tip[k] = P[:, :2]
            if s == 'hard_palate': pal[k] = P[:, :2]
            while i < len(P) - 1 or (i == 0 and len(P) == 1):     # runs of seen and inferred points
                j = i + 1
                while j < len(P) - 1 and P[j, 2] == P[i, 2]: j += 1
                q = thin(P[i:j + 1, :2]); L.append([ORDER.index(s), int(P[i, 2]), *np.round(q * 10).astype(int).ravel().tolist()]); i = max(j, 1)
                if len(P) == 1: break
        R.append(dict(f=k, L=L))
    return R, tip, pal
def add_jaw(R):
    """The jaw as one shape, read once and moved with the tracked jaw as in articulatory_control/film/overlay.py. Skipped when the outline table
    already holds it. rigid.npz (film/track_rigid.py) has two points of the jaw and the quality of the match in every frame."""
    if any(l[0] == ORDER.index('jaw') for r in R for l in r['L']): return sum(l[0] == ORDER.index('jaw') and not l[1] for r in R for l in r['L'])
    p, o = INP / 'rigid.npz', MODEL / 'film/overlay.py'
    if not p.exists() or not o.exists(): print('No jaw outline: rigid.npz or overlay.py is missing'); return None
    import re; J = np.array([[float(v) for v in q] for q in re.findall(r'\((\d+), (\d+)\)', re.search(r'^JAW = np\.array\(\[(.*?)\]', o.read_text(), re.M).group(1))]); q = np.load(p); L, M, cc = q['Linc'], q['menton'], q['cc']; ang = lambda f: np.arctan2(*(M[f] - L[f])[::-1]); weak = 0
    for r in R:
        f = r['f']; a = ang(f) - ang(100); c, s = np.cos(a), np.sin(a); P = (J - L[100]) @ np.array([[c, s], [-s, c]]) + L[f]; ok = int(cc[f] > .9); weak += not ok; r['L'].append([ORDER.index('jaw'), ok, *np.round(P * 10).astype(int).ravel().tolist()])
    return weak
def sounds(U):
    """Where each item's vowel and consonant are held, with the windows of articulatory_control/film/muscle_fit.py: the middle third of the vowel, and the closure or constriction.
    Consonants after the vowel are left out: their closure runs past the end of the stretch that the model was fitted to."""
    q = pick('muscles.pkl'); T = starts(); out = []
    for i, d in enumerate((q or {}).get('items', [])):
        u = U[i]; at = lambda k: round(T[u['id']] + k * DT, 4)
        for kind, s, (a, b) in (('vowel', d['vowel'], d['v']), ('consonant', d['C'], d['c'])):
            if b > d['end']: continue
            a, b = at(a), at(b); out.append(dict(s=s, kind=kind, id=u['id'], a=a, b=b, f=int(np.clip(round(((a + b) / 2 - u['lag']) * FPS), *u['frames']))))
    return out
def head(R, tip, pal):
    """Where the upper jaw sits in each frame: angle and offset from centimeters (x to the lips, y up) to film pixels. The hard palate, which
    is rigid, gives the movement from frame to frame; the tongue tip, given both in centimeters and in pixels, gives the origin."""
    fr = sorted(pal); ref = pal[fr[len(fr) // 2]]; M = {}
    for k in fr:
        P = pal[k]; n = min(len(P), len(ref)); a_, b_ = ref[:n] - ref[:n].mean(0), P[:n] - P[:n].mean(0); th = np.arctan2((a_[:, 0] * b_[:, 1] - a_[:, 1] * b_[:, 0]).sum(), (a_ * b_).sum()); c, s = np.cos(th), np.sin(th); Q = np.array([[c, -s], [s, c]]); M[k] = (th, P[:n].mean(0) - Q @ ref[:n].mean(0))
    X, Z = [], []
    for k in fr:
        x, y = num(TR[k]['tongue_tip_x_cm']), num(TR[k]['tongue_tip_y_cm'])
        if x is None or k not in tip: continue
        th, o = M[k]; c, s = np.cos(th), np.sin(th); X.append([x * PX, -y * PX]); Z.append((np.array([[c, s], [-s, c]]) @ (tip[k] - o).T).T)
    X = np.array(X); o0 = np.zeros(2); phi = 0.
    for _ in range(30):                                          # nearest traced point to the stated tip, then the rigid motion that brings them together
        c, s = np.cos(phi), np.sin(phi); W = X @ np.array([[c, s], [-s, c]]) + o0
        if _ == 0: o0 = np.median([z[-1] for z in Z], 0) - np.median(X, 0); W = X + o0
        N = np.array([z[np.argmin(np.hypot(*(z - w).T))] if _ else z[-1] for z, w in zip(Z, W)]); a_, b_ = X - X.mean(0), N - N.mean(0); phi = np.arctan2((a_[:, 0] * b_[:, 1] - a_[:, 1] * b_[:, 0]).sum(), (a_ * b_).sum()); c, s = np.cos(phi), np.sin(phi); o0 = N.mean(0) - np.array([[c, -s], [s, c]]) @ X.mean(0)
    c, s = np.cos(phi), np.sin(phi); W = X @ np.array([[c, s], [-s, c]]) + o0; err = np.hypot(*(W - N).T); print('origin of the centimeter frame', o0.round(1), 'turned by %.2f degrees; tongue tip off by %.2f px at the median, %.2f px at the 95th percentile' % (np.degrees(phi), np.median(err), np.percentile(err, 95)))
    for r in R: th, o = M[r['f']]; c, s = np.cos(th), np.sin(th); w = np.array([[c, -s], [s, c]]) @ o0 + o; r['h'] = [round(float(th + phi), 4), round(float(w[0]), 1), round(float(w[1]), 1)]

if __name__ == '__main__':
    U = [utterance(u) for u in plan()]
    for u in U[:31]: u['phones'] = item_phones(u)
    for u in U:                                                  # formants only where the mouth is open: inside /n/, closures, and noise the estimates do not describe the tract from glottis to lips
        T, vo = u.pop('_v'); op = np.zeros(len(T), bool); G = np.full((len(T), 3), np.nan)
        for p in u['phones']: op |= (T >= p['a']) & (T <= p['b']) & (p['p'][0] in 'iɪɛæɑʊuəʌɔaoɚwjl')
        W = np.where(op & vo)[0]
        for r in np.split(W, np.where(np.diff(W) > 4)[0] + 1):
            if len(r) > 2: G[r] = formant_track(T[r])
        u['sound'].update({k: r_(G[:, j], 0) for j, k in enumerate(('F1', 'F2', 'F3'))})
    used = add_model(U) if INP.exists() else []; need = {f for u in U for f in range(u['frames'][0], u['frames'][1] + 1)}
    R, tip, pal = outlines(need); head(R, tip, pal); weak = add_jaw(R)
    al = np.arange(0, len(Y) / FS, DT); meta = dict(fps=FPS, px_per_cm=PX, made=datetime.date.today().isoformat(), model_files=used, structures=ORDER, jaw_weak=weak, frames=len(R), sounds=sounds(U), align=dict(dt=DT, db=[int(x) for x in np.round(np.maximum(rms_db(al) - TOP, -60))]))
    with open(OUT / 'film.json', 'w', encoding='utf-8') as f: f.write('{"meta":' + json.dumps(meta) + ',\n"utterances":[\n' + ',\n'.join(json.dumps(u, ensure_ascii=False, separators=(',', ':')) for u in U) + '\n]}\n')
    with open(OUT / 'outlines.json', 'w') as f: f.write('[\n' + ',\n'.join(json.dumps(r, separators=(',', ':')) for r in R) + '\n]\n')
    print(len(U), 'utterances,', len(R), 'frames,', 'model files:', ', '.join(used) or 'none', '|', *(f'{p.name} {p.stat().st_size / 1e6:.2f} MB' for p in sorted(OUT.glob('*.json'))))
