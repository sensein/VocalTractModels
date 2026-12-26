"""Recordings of one person under auditory perturbation: file format, reader, writer, and fit. The format is described in docs/data_format.md.

python people/session.py FOLDER            fit one session
python people/session.py --example FOLDER  write a simulated session in the same format"""
import sys, pathlib, csv, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from people.talker import *
def read(folder, measure='F1', dur=.4):
    """-> dict(shifts, masked, onset, Y): log change from the person's own unshifted trials, trials x 5-ms steps."""
    d = pathlib.Path(folder); info = json.loads((d / 'session.json').read_text()); T = list(csv.DictReader(open(d / 'trials.csv'))); n = int(round(dur / DT)); tm = np.arange(n) * DT * 1000; C = {}
    for r in csv.DictReader(open(d / 'tracks.csv')):
        v = r.get(f'{measure}_hz') or ''
        if v: C.setdefault(int(r['trial']), []).append((float(r['time_ms']), float(v)))
    keep, Y = [], []
    for r in T:
        q = np.array(sorted(C.get(int(r['trial']), [])))
        if r.get('exclude', '0') == '1' or len(q) < 10 or q[-1, 0] < dur * 1000 * .8: continue
        Y.append(np.log(np.interp(tm, q[:, 0], q[:, 1]))); keep.append(r)
    Y = np.array(Y); s = np.array([float(r[f'shift_{measure}_log'] or 0) if r.get(f'shift_{measure}_log') else 0. for r in keep]); masked = np.array([r.get('masked', '0') == '1' for r in keep]); base = np.array([r.get('phase', '') == 'baseline' for r in keep]); base = base if base.sum() >= 5 else (s == 0) & ~masked
    Y = Y - np.median(Y[base], 0); on = np.array([float(r.get('shift_onset_ms') or 0) for r in keep if float(r.get(f'shift_{measure}_log') or 0) != 0]); return dict(shifts=s, masked=masked, onset=float(np.median(on)) / 1000 if len(on) else 0., Y=Y, latency=info.get('loop_latency_ms', 0) / 1000, info=info)
def write(folder, q, shifts, masked=None, seed=0, f1=600., latency_ms=15.):
    """A simulated talker saved in the same format."""
    d = pathlib.Path(folder); d.mkdir(parents=True, exist_ok=True); m = np.zeros(len(shifts), bool) if masked is None else masked; Y, _ = run(q._replace(tauA=q.tauA + latency_ms / 1000), shifts, m, rng=np.random.default_rng(seed)); (d / 'session.json').write_text(json.dumps(dict(format=1, speaker='sim01', hop_ms=5, loop_latency_ms=latency_ms, vowel='ɛ', simulated=True), ensure_ascii=False, indent=1)); first = int(np.argmax(np.array(shifts) != 0))
    w = csv.writer(open(d / 'trials.csv', 'w')); w.writerow(['trial', 'phase', 'word', 'shift_F0_log', 'shift_F1_log', 'shift_F2_log', 'shift_onset_ms', 'masked', 'exclude']); [w.writerow([i + 1, 'baseline' if i < first else 'test', 'head', 0, round(float(s), 5), 0, 0, int(m[i]), 0]) for i, s in enumerate(shifts)]
    w = csv.writer(open(d / 'tracks.csv', 'w')); w.writerow(['trial', 'time_ms', 'F0_hz', 'F1_hz', 'F2_hz']); [w.writerow([i + 1, t * 5, '', round(float(f1 * np.exp(y)), 1), '']) for i, r in enumerate(Y) for t, y in enumerate(r)]
def fit_folders(folders, measure='F1', **k):
    S = [read(f, measure) for f in folders]; p, c = fit(S, **k); p['tauA'] -= np.mean([s['latency'] for s in S]); return p, S
if __name__ == '__main__':
    if sys.argv[1] == '--example': write(sys.argv[2], Talker(), np.r_[np.zeros(20), pulse_session(140, seed=3)]); print('written')
    else: p, S = fit_folders(sys.argv[1:]); print(json.dumps({k: round(float(v), 3) for k, v in p.items()}))
