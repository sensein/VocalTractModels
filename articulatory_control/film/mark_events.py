"""Sound event marks for the film: two readings by eye and one fixed rule per event (film/landmark_rules.py), combined into one table.

Reading 1 was made on whole items (events_first.json). Reading 2 was made on 105 ms windows in random order, without times or item names
(events_second.json, events_sentences.json). The time is the mean of the readings; earliest and latest cover both readings and the interval read.
Lip contact and velum opening are read from the picture, frame by frame, and carry one frame (33 ms) of uncertainty.
  mark_events.py FOLDER   writes events.csv, items.csv, and sentence_segments.csv there, and updates results/film_events.json"""
import sys, pathlib, json, csv; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.audio import load, ITEMS; from film.paths import DATA
import numpy as np; from math import gcd; from scipy.signal import resample_poly
import film.landmark_rules as LR
M = pathlib.Path(__file__).parent / 'marks'; CUE = dict(sv='voicing onset', cl='closure', con='constriction', nc='nasal closure', nr='nasal release', off1='voicing offset', rel='release', v2='voicing onset', vw='vowel onset', fcl='closure', offf='voicing offset', frel='release', end='voicing offset')
TOL = {'release': 5, 'voicing onset': 8, 'closure': 10, 'nasal closure': 10, 'nasal release': 10, 'constriction': 15}; WIDTH = {'release': .001, 'voicing onset': .004, 'vowel onset': .004, 'voicing offset': .008}
def combine(S, cue, a, b, rng):
    v = [q for q in (a, b) if q is not None]; t = float(np.mean(v)); w = WIDTH.get(cue, .005); lo, hi = min([t - w, *v, *rng]), max([t + w, *v, *rng]); r = None
    if cue in LR.RULE: r = LR.RULE[cue](S, t, LR.SET[0])
    near = r is not None and abs(r - t) * 1000 <= TOL[cue]; same = len(v) > 1 and abs(v[0] - v[1]) * 1000 <= TOL.get(cue, 10)
    return dict(time_s=round(t, 4), earliest_s=round(lo, 4), latest_s=round(hi, 4), reading_1_s=a, reading_2_s=b, rule_s=None if r is None else round(r, 4), confidence='one reading' if cue not in TOL else 'high' if near and same else 'medium' if near or same else 'low')
def items(S):
    A, B = (json.load(open(M / f'events_{n}.json')) for n in ('first', 'second')); out = []
    for i, (n, a, b) in enumerate(zip(ITEMS, A, B)):
        q = n.replace("'", ''); C1, C2 = (q[2] if len(q) >= 4 or q[1] == 'ə' else ''), (q[-1] if q[-1] in 'ptkn' else '')
        for c, v in a.items():
            t, rng = (v[0], v[1:]) if isinstance(v, list) else (v, []); ph = C2 if c in ('fcl', 'frel', 'offf') or (c == 'nc' and C2 == 'n') or (c == 'off1' and not C1) else C1 if c in ('cl', 'con', 'nc', 'nr', 'rel', 'off1') else ''
            out.append(dict(utterance=f'item {i + 1}', label=n, phone=ph, event=CUE[c], source='sound', status='measured', key=c, i=i, **combine(S, CUE[c], t, b.get(c), rng)))
        def none(ev, ph, st, note): out.append(dict(utterance=f'item {i + 1}', label=n, phone=ph, event=ev, source='sound', status=st, key='', i=i, note=note))
        if C1 in tuple('dgnz') or C1 == '' and False: none('voicing onset', C1, 'continues', 'voicing runs through the consonant')
        if C1 in tuple('sz'): none('closure', C1, 'absent', 'a fricative has no closure')
        if q == 'həpɛn': none('nasal release', 'n', 'absent', 'closed until voicing ends')
    return out
def sentences(S):
    out = []
    for m in json.load(open(M / 'events_sentences.json')):
        cue = 'release' if m['phone'] == 'ð' else m['cue']; d = dict(utterance=f"sentence {m['sentence']}", label='', phone=m['phone'].rstrip('+'), event=cue, source='sound', key='', seg=m['segment'], i=None)
        if m['second'] is None: out.append(dict(d, status='not visible', note='no clear change in the sound')); continue
        c = combine(S, cue, None, m['second'][0], m['second'][1:]); c['reading_1_s'] = m['first']; r = c['rule_s']; near = r is not None and abs(r - c['time_s']) * 1000 <= TOL[cue]; same = abs(m['first'] - c['time_s']) * 1000 <= TOL[cue]; c['confidence'] = 'high' if near and same else 'medium' if near or same else 'low'; out.append(dict(d, status='measured', **c))
    return out
def picture(rows):
    """Lip contact in /p b/ and velum opening around /n/, from the traced outline."""
    from film.outline import port, Q; from film.track_lip_outline import opening
    from film.fit_sentences import LAGS; g = opening(Q['Z'], Q['L'])[0]; p = port(); t = (np.arange(len(g)) + 48) / 30.005; lag = np.load('results/sync.npz')['lag']; out = []
    def span(on, c, w): k = np.where((np.abs(t - c) < w) & on)[0]; k = k[np.argsort(np.abs(t[k] - c))]; return None if not len(k) else (lambda a, b: (a, b))(*grow(on, k[0]))
    def grow(on, k):
        a = b = k
        while a > 0 and on[a - 1]: a -= 1
        while b < len(on) - 1 and on[b + 1]: b += 1
        return a, b
    for r in [r for r in rows if r['status'] == 'measured' and ((r['event'] == 'closure' and r['phone'] in 'pb') or r['event'] == 'nasal closure')] + [r for r in rows if r['status'] == 'not visible' and r['event'] == 'nasal closure']:
        L = lag[r['i']] if r['i'] is not None else LAGS[int(r['utterance'][-1]) - 1]; c = r.get('time_s') or 54.245; lips = r['event'] == 'closure'; s = span(g < .06 if lips else p >= .10, c - L + (.06 if lips else .03), .10)
        for e, j in zip(('lip contact start', 'lip contact end') if lips else ('velum open start', 'velum open end'), s or (None, None)):
            d = dict(utterance=r['utterance'], label=r['label'], phone=r['phone'], event=e, source='picture', key='', i=r['i'], seg=r.get('seg'))
            if j is None: out.append(dict(d, status='not visible')); continue
            q = t[j] + L + (-.0167 if 'start' in e else .0167); out.append(dict(d, status='measured', time_s=round(float(q), 3), earliest_s=round(float(q - .0265), 3), latest_s=round(float(q + .0265), 3), confidence='medium', note=f'frame {j + 48}'))
    return out
COLS = 'utterance,label,phone,event,source,status,time_s,earliest_s,latest_s,confidence,reading_1_s,reading_2_s,rule_s,note'.split(',')
def sound(): y, fs = load(); fs = int(fs); g = gcd(LR.SR, fs); return LR.Snd(resample_poly(y, LR.SR // g, fs // g))
def update(R):
    """Put the new marks where the model and tracing scripts read them (ms)."""
    f = 'results/film_events.json'; E = json.load(open(f)); T = [{r['key']: r['time_s'] for r in R if r['i'] == i and r['key']} for i in range(31)]
    for e, k in zip(E, T):
        ms = lambda c: int(round(k[c] * 1000)); n = e['item'].replace("'", ''); on = 'vw' if 'vw' in k else 'nr' if 'nr' in k else 'sv'
        if n[:2] != 'hə' and len(n) == 3: on = 'vw'
        for q in ('clo', 'burst', 'VOT', 'closure', 'clo2', 'burst2', 'nc', 'nr'): e.pop(q, None)
        if 'cl' in k: e['clo'] = ms('cl')
        if 'rel' in k: e['burst'] = ms('rel'); e['closure'] = e['burst'] - e['clo']; e['VOT'] = ms('vw') - e['burst']
        if 'fcl' in k: e['clo2'], e['burst2'] = ms('fcl'), ms('frel')
        if 'nc' in k: e['nc'] = ms('nc')
        if 'nr' in k: e['nr'] = ms('nr')
        if 'con' in k: e['con'] = ms('con')
        e['v_on'] = ms(on); e['v_off'] = ms('fcl' if 'fcl' in k else 'end'); c1 = next((c for c in ('cl', 'nc', 'con') if c in k and not (n.endswith('n') and c == 'nc')), None); full = 'off1' in k or 'rel' in k
        if n[0] == 'h' and n[1] == 'ə': e['schwa'] = [ms('sv'), ms(c1)]; e['voiced'] = [[ms('sv'), ms(c1)], [ms(on), e['v_off']]] if c1 != 'nc' else [[ms('sv'), e['v_off']]]
        elif c1: e['voiced'] = [[ms('sv'), ms(c1)], [ms(on), e['v_off']]]
        else: e['voiced'] = [[e['v_on'], e['v_off']]]
    json.dump(E, open(f, 'w'), ensure_ascii=False, indent=0); return E
def segments(R):
    """Phone boundaries of the sentences, moved to the marked event where there is one."""
    from film.sentences import SEG0 as SEG; out = []
    for s in (0, 1):
        G = [list(q) for q in SEG[s]]; how = ['estimate'] * (len(G) + 1); src = [r for r in R if r['utterance'] == f'sentence {s + 1}' and r['status'] == 'measured' and r['source'] == 'sound']
        for r in src:
            n = r['seg']; p = G[n][0]; at = n if (r['event'] in ('closure', 'constriction', 'nasal closure', 'voicing onset') or p.endswith('+') or p == 'ð') else n + 1; how[at] = r['event']; t = r['time_s']
            if at < len(G): G[at][1] = t
            if at: G[at - 1][2] = t
        out += [(s + 1, p, round(a, 4), round(b, 4), h) for (p, a, b), h in zip(G, how)]
    return out
if __name__ == '__main__':
    out = pathlib.Path(sys.argv[1]); S = sound(); R = items(S) + sentences(S); E = update(R)
    for r in R:
        if r['status'] == 'measured' and r['rule_s'] is not None and r['confidence'] != 'high' and not r.get('note'): r['note'] = f"rule {1000 * (r['rule_s'] - r['time_s']):+.0f} ms"
    seg = segments(R); P = picture(R)
    with open(out / 'events.csv', 'w', newline='') as f: w = csv.DictWriter(f, COLS, extrasaction='ignore'); w.writeheader(); w.writerows(sorted(R + P, key=lambda r: (r['utterance'].split()[0], int(r['utterance'].split()[1]), r.get('time_s') or 1e9)))
    with open(out / 'sentence_segments.csv', 'w', newline='') as f: w = csv.writer(f); w.writerow('sentence,phone,start_s,end_s,start_marked_by'.split(',')); w.writerows([(s, p, f'{a:.3f}', f'{b:.3f}', h) for s, p, a, b, h in seg])
    lag = np.load('results/sync.npz')['lag']; ms = lambda v: '' if v is None else f'{v / 1000:.3f}'
    with open(out / 'items.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow('item,closure_s,release_s,vowel_onset_s,voice_offset_s,final_closure_s,final_release_s,F1_hz,F2_hz,F3_hz,sound_minus_picture_s'.split(','))
        for i, (e, l) in enumerate(zip(E, lag)): g = lambda k: next((int(r['time_s'] * 1000) for r in R if r['i'] == i and r['key'] == k), None); w.writerow([e['item'], ms(g('cl')), ms(g('rel')), ms(g('vw') or g('nr')), ms(g('end') or g('offf') or g('off1')), ms(g('fcl')), ms(g('frel')), *[int(v) for v in e['F']], f'{l:.3f}'])
    m = [r for r in R if r['status'] == 'measured']; print(len(R + P), 'rows;', {c: sum(r['confidence'] == c for r in m) for c in ('high', 'medium', 'low', 'one reading')})
    for ev in TOL: d = [(r['reading_2_s'] - r['reading_1_s']) * 1000 for r in m if r['event'] == ev and r['reading_2_s'] and r['i'] is not None]; q = [(r['rule_s'] - r['time_s']) * 1000 for r in m if r['event'] == ev and r['rule_s']]; print(f'{ev:15s} two readings: n {len(d)}, median difference {np.median(np.abs(d)):.1f} ms, 90% under {np.percentile(np.abs(d), 90):.1f}; rule: applies {len(q)} of {sum(r["event"] == ev for r in m)}, median {np.median(q):+.1f}, median size {np.median(np.abs(q)):.1f}')
    for r in P:
        if 'lip contact' in r['event'] and r['status'] == 'measured': s = next((x['time_s'] for x in R if x['utterance'] == r['utterance'] and x['phone'] == r['phone'] and x['status'] == 'measured' and x['event'] == ('closure' if 'start' in r['event'] else 'release') and abs(x['time_s'] - r['time_s']) < .12), None); print(r['utterance'], r['phone'], r['event'], r['time_s'], 'sound', s, 'difference ms', None if s is None else round((r['time_s'] - s) * 1000))
    json.dump([list(x) for x in seg], open('results/sentence_segments.json', 'w'), ensure_ascii=False)
