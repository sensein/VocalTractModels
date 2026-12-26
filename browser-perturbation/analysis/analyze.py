"""Compensation, adaptation, and aftereffect from a session of the page, in the
measures of the control model (articulatory control of the Ken Stevens film,
experiments/perturb.py), so that a person and a simulated speaker can be compared.

  python analyze.py SESSION.zip [--out DIR] [--model perturb_E12.json] [--formants harmonic|online|praat]

within-trial designs give E1: the response as a fraction of the baseline, positive
when it opposes an upward shift, every 5 ms from 300 ms before the shift reaches
the ear; comp_300ms and comp_end in percent of the shift; latency_ms.
sustained designs give E2: for each trial [early, middle], in percent of the shift.

Times: the shift is written at a known sample, reaches the ear after the output
delay, and the response returns after the input delay. The sum of the two is the
measured round trip of the device, so subtracting it gives latency from the ear."""
import argparse, json, os, pathlib, sys, warnings
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")      # small matrices; threads only slow them down
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from read_session import Session
DT, PRE, POST = .005, .3, .9
ONLINE_LAG = .015                       # the online tracker is about 15 ms late (test/bench.js, section glide)

def steady(y, v):
    """Takes single errors out of the live track: running median over 55 ms, and nothing more than 30% from the median of the trial."""
    p = np.pad(y, 5, constant_values=np.nan); w = np.lib.stride_tricks.sliding_window_view(p, 11)
    with warnings.catch_warnings(): warnings.simplefilter('ignore'); y = np.nanmedian(w, 1); m = np.nanmedian(np.where(v, y, np.nan))
    return y, m

def track(S, t, which, method):
    """F1, F2, or F0 of the produced sound every 5 ms, on the time of the recording."""
    fr = S.frames(t); fs = S.info['device']['sampleRate']; grid = np.arange(0, t['duration_s'], DT); v = fr['voiced'] > 0
    if method == 'online':
        y = fr[which]; ok = v & (y > 0); tm = fr['sample'] / fs + 128 / fs - (ONLINE_LAG if which != 'f0' else .012)
        if ok.sum() < 5: return grid, np.full(len(grid), np.nan)
        out = np.interp(grid, tm[ok], y[ok]); gap = np.interp(grid, tm, v.astype(float)) < .5
        if which != 'f0': out, m = steady(np.where((grid < tm[ok][0]) | (grid > tm[ok][-1]), np.nan, out), ~gap); out[np.abs(out / m - 1) > .3] = np.nan
        out[gap] = np.nan; return grid, out
    if method == 'harmonic' and which != 'f0':
        import harmonic_formants as H
        x, _, fs = S.audio(t); s = lambda k: (lambda ok: np.interp(grid, fr['sample'][ok] / fs + 128 / fs - .015, fr[k][ok], left=np.nan, right=np.nan))(v & (fr[k] > 0)) if (v & (fr[k] > 0)).sum() > 5 else np.full(len(grid), np.nan)
        f0 = s('f0'); f0[np.interp(grid, fr['sample'] / fs, v.astype(float)) < .5] = np.nan; F = H.formants(x, fs, grid, f0, order=19 if np.nanmedian(f0) < 170 else 17); ref, m = steady(s(which), np.isfinite(f0)); y = H.pick(F, ref, ref)[0]; y[(np.abs(y / ref - 1) > .3) | (np.abs(y / m - 1) > .3)] = np.nan; return grid, y
    import parselmouth
    x, _, fs = S.audio(t); snd = parselmouth.Sound(x, fs); e = S.info['engine']
    if which == 'f0': p = snd.to_pitch_ac(time_step=DT, pitch_floor=e['f0Floor'], pitch_ceiling=e['f0Ceil']); y = np.array([p.get_value_at_time(q) for q in grid])
    else:
        # The number of formants follows from the order chosen in calibration: order / 2 coefficients over half the analysis rate.
        top = 5000 * 17 / e['order'] if e['analysisHz'] == 16000 else 5000 * 13 / e['order']
        f = snd.to_formant_burg(time_step=DT, max_number_of_formants=5, maximum_formant=float(np.clip(top, 4500, 7500)), window_length=.02); i = 1 if which == 'f1' else 2; y = np.array([f.get_value_at_time(i, q) for q in grid])
        ref = np.median(fr[which][v & (fr[which] > 0)]) if v.any() else np.nan; y[np.abs(y / ref - 1) > .35] = np.nan            # another formant was picked
    tm = fr['sample'] / fs; y[np.interp(grid, tm, v.astype(float)) < .5] = np.nan; return grid, y

MEL = 1127.01048
def within_vector(S, method, boot, seed=0):
    """Shifts of F1 and F2 together: the change against the control trials, in mels, projected on the direction opposite to the shift (Niziolek and Guenther, 2013)."""
    rtl = (S.info.get('deviceDelay') or {}).get('medianMs'); lag = (rtl or 0) / 1000; tm = np.arange(-PRE, POST, DT); X, sh = [], []
    for t in S.valid():
        if t['phase'] != 'test' or not np.isfinite(t['shift_onset_s']): continue
        on = t['shift_onset_s'] + lag; q = []
        for w in ('f1', 'f2'):
            g, y = track(S, t, w, method); k = (g >= on - .2) & (g < on); b = np.nanmedian(y[k]) if np.isfinite(y[k]).any() else np.nan; ok = np.isfinite(y); q.append(np.interp(tm, g[ok] - on, MEL * np.log((700 + y[ok]) / (700 + b)), left=np.nan, right=np.nan) if np.isfinite(b) else None)
        if any(v is None for v in q): continue
        X.append(q); sh.append((t['f1_shift'], t['f2_shift']))
    X, sh = np.array(X), np.array(sh); D = np.hypot(*sh.T); C = X[D == 0]; out = {}
    if len(C) < 2: raise SystemExit('Fewer than two control trials with a voice.')
    def resp(c, p, s): n = np.hypot(*s.T)[:, None]; return np.nanmean(np.einsum('pk,pkt->pt', s / n, np.nanmean(c, 0)[None] - p) / n, 0)
    def measures(m): return dict(comp_300ms=float(np.nanmean(m[(tm >= .275) & (tm <= .325)]) * 100), comp_end=float(np.nanmean(m[(tm >= .75) & (tm < .9)]) * 100), latency_ms=float(onset(m, tm) * 1000))
    r = np.random.default_rng(seed)
    for name, s in [('all', D > 0), ('up', (D > 0) & (sh[:, 0] > 0)), ('down', (D > 0) & (sh[:, 0] < 0))]:
        if s.sum() < 2: continue
        P, V = X[s], sh[s]; m = resp(C, P, V); L = float(np.median(D[s])); o = measures(m); o.update(n_shifted=int(s.sum()), n_control=len(C), shift=L, unit='mel', direction=(V.mean(0) / np.hypot(*V.mean(0))).tolist() if name != 'all' else None, curve=(m * L).tolist())
        B = [list(measures(resp(C[r.integers(len(C), size=len(C))], P[j], V[j])).values()) for j in (r.integers(len(P), size=len(P)) for _ in range(boot))]
        if B: o['ci95'] = {k: np.nanpercentile(np.array(B)[:, i], [2.5, 97.5]).tolist() for i, k in enumerate(('comp_300ms', 'comp_end', 'latency_ms'))}
        out[name] = o
    out['time_ms'] = (tm * 1000).round().tolist(); out['latency_corrected_for_device'] = rtl is not None; return out

def onset(y, tm, lo=.03, hi=.6):
    """Change point of the response: zero, then a line, by least squares over a grid
    of onsets. The line is fitted only up to 70% of the first peak, because
    responses overshoot or level off after it. The same rule applies to a person
    and to the model."""
    k = np.convolve(np.nan_to_num(y), np.ones(7) / 7, 'same'); w = np.where((tm >= lo) & (tm <= hi))[0]; pk = k[w].max()
    if not pk > 0: return np.nan
    top = w[np.argmax(k[w] >= .95 * pk)]; end = tm[w[0] + np.argmax(k[w[0]:top + 1] >= .7 * pk)]
    s = (tm >= -.15) & (tm <= end) & np.isfinite(y); x, z = tm[s], y[s]; best = (np.inf, np.nan)
    for t0 in np.arange(0, end - .01, .001):
        r = np.maximum(0, x - t0); c = max(0, (r @ z) / (r @ r + 1e-12)); e = ((z - c * r) ** 2).sum()
        if e < best[0]: best = (e, t0)
    return best[1]

def within(S, which, shift_of, method, boot, seed=0):
    rtl = (S.info.get('deviceDelay') or {}).get('medianMs'); lag = (rtl or 0) / 1000; tm = np.arange(-PRE, POST, DT); rows, sh = [], []
    for t in S.valid():
        if t['phase'] != 'test' or not np.isfinite(t['shift_onset_s']): continue
        g, y = track(S, t, which, method); on = t['shift_onset_s'] + lag; b = np.nanmedian(y[(g >= on - .2) & (g < on)]) if np.any((g >= on - .2) & (g < on)) else np.nan
        if not np.isfinite(b): continue
        ok = np.isfinite(y); r = np.interp(tm, g[ok] - on, y[ok] / b, left=np.nan, right=np.nan); rows.append(r); sh.append(shift_of(t))
    rows, sh = np.array(rows), np.array(sh); C = rows[sh == 0]; out = {}
    if len(C) < 2: raise SystemExit('Fewer than two control trials with a voice.')
    def resp(c, p, s): return np.nanmean(np.array([(np.nanmean(c, 0) - q) / np.nanmean(c, 0) / v for q, v in zip(p, s)]), 0)      # share of the shift that is opposed
    def measures(m):
        return dict(comp_300ms=float(np.nanmean(m[(tm >= .275) & (tm <= .325)]) * 100), comp_end=float(np.nanmean(m[(tm >= .75) & (tm < .9)]) * 100), latency_ms=float(onset(m, tm) * 1000))
    r = np.random.default_rng(seed)
    for name, s in [('all', sh != 0), ('up', sh > 0), ('down', sh < 0)]:
        if s.sum() < 2: continue
        P, V = rows[s], sh[s]; m = resp(C, P, V); o = measures(m); o.update(n_shifted=int(s.sum()), n_control=len(C), shift=float(np.median(np.abs(V))), curve=(m * np.median(np.abs(V))).tolist())
        B = []
        for _ in range(boot): i, j = r.integers(len(C), size=len(C)), r.integers(len(P), size=len(P)); B.append(list(measures(resp(C[i], P[j], V[j])).values()))
        if B: o['ci95'] = {k: np.nanpercentile(np.array(B)[:, i], [2.5, 97.5]).tolist() for i, k in enumerate(('comp_300ms', 'comp_end', 'latency_ms'))}
        out[name] = o
    out['time_ms'] = (tm * 1000).round().tolist(); out['latency_corrected_for_device'] = rtl is not None; return out

def sustained(S, which, shift_of, method):
    T = []
    for t in S.valid():
        g, y = track(S, t, which, method); a, b = t['voice_onset_s'], t['voice_offset_s'] if np.isfinite(t['voice_offset_s']) else t['duration_s']
        T.append((t['phase'], t['condition'], shift_of(t), np.nanmean(y[(g >= a + .05) & (g < a + .11)]), np.nanmean(y[(g >= a + .4 * (b - a)) & (g <= a + .6 * (b - a))])))
    base = [i for i, q in enumerate(T) if q[0] == 'baseline' and q[1] != 'probe']; b0 = np.nanmean([[T[i][3], T[i][4]] for i in base], 0); full = max((q[2] for q in T), key=abs); val = lambda q: ((b0 - np.array(q[3:])) / b0 / full * 100).tolist()
    seq = {p: [val(q) for q in T if q[0] == p and q[1] != 'probe'] for p in ('baseline', 'ramp', 'hold', 'washout')}; m = lambda a, i=0: float(np.nanmean(np.array(a)[:, i])) if len(a) else None
    ps = np.nanstd(np.array(seq['baseline'])[:, 0], ddof=1) if len(base) > 1 else np.nan; h = np.array(seq['hold'])[:, 0]; n = np.arange(1, len(h) + 1); fit = None
    if len(h) >= 10 and np.isfinite(h).all():
        e = [(((h - (g := 1 - np.exp(-n * k)) * ((g @ h) / (g @ g))) ** 2).sum(), k) for k in np.geomspace(.005, 1, 200)]; k = min(e)[1]; g = 1 - np.exp(-n * k); as_ = float((g @ h) / (g @ g)); fit = dict(rate_per_trial=float(k), asymptote=as_) if abs(as_) < 1.5 * abs(h[-10:].mean()) else None      # no fit where the curve has not begun to level off
    return dict(E2=seq['hold'] + seq['washout'], n_hold=len(seq['hold']), phases=seq, probes=[val(q)[1] for q in T if q[1] == 'probe'], baseline_sd=float(ps), adaptation=m(seq['hold'][-10:]), aftereffect=m(seq['washout'][:5]), washout_end=m(seq['washout'][-5:]), fit=fit, columns=['early (50 to 110 ms after voice onset, before feedback of the trial can act)', 'middle of the vowel'])

def compare(R, path, kind):
    M = json.load(open(path)); out = {}
    if kind == 'E1' and 'E1' in M:
        c = R['E1'].get('up') or R['E1']['all']; y = np.array(c['curve']); tm = np.array(R['E1']['time_ms'])
        for s, m in M['E1'].items():
            if not isinstance(m, dict): continue
            q = np.array(m['curve']); x = (np.arange(len(q)) - 60) * 5.; z = np.interp(tm, x, q, left=0); ok = np.isfinite(y) & (tm <= x[-1]); out[s] = dict(rms_difference_percent_of_shift=float(np.sqrt(np.mean((y[ok] - z[ok]) ** 2)) / c['shift'] * 100), model=dict(comp_300ms=m['comp_300ms'], comp_end=m['comp_end'], latency_ms=float(onset(np.interp(tm, x, q, left=0), tm / 1000) * 1000) if q.max() > 0 else None))      # latency by the same rule as for the person
    if kind == 'E2' and 'E2' in M:
        a, b = np.array(R['E2']['E2']), np.array(M['E2']); n = min(len(a), len(b)); out['DIVA'] = dict(rms_difference_percent_of_shift=float(np.sqrt(np.nanmean((a[:n, 0] - b[:n, 0]) ** 2))), model_adaptation=float(b[30:40, 0].mean()), model_aftereffect=float(b[40:45, 0].mean()))
    return out

def figure(R, S, out, model):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    if 'E1' in R:
        tm = np.array(R['E1']['time_ms'])
        for k, c in (('up', '#c2410c'), ('down', '#0b5cad')):
            if k in R['E1']: ax.plot(tm, np.array(R['E1'][k]['curve']) / R['E1'][k]['shift'] * 100, c, label=f'Shift {k}')
        if model and 'E1' in (M := json.load(open(model))):
            for s, ls in (('DIVA', '-'), ('SFC', '--')):
                if s in M['E1']: q = np.array(M['E1'][s]['curve']) / .25 * 100; ax.plot((np.arange(len(q)) - 60) * 5, q, '0.5', ls=ls, label=f'Model, {s}')
        ax.axvline(0, color='0.8', lw=1); ax.axhline(0, color='0.8', lw=1); ax.set(xlabel='Time after the shift reached the ear (ms)', ylabel='Compensation (% of shift)', xlim=(-300, 900)); ax.legend(frameon=False)
    else:
        n = 0
        for p, q in R['E2']['phases'].items():
            if not q: continue
            a = np.array(q); x = np.arange(n + 1, n + len(a) + 1); ax.plot(x, a[:, 0], 'o', ms=4, color='#0b5cad', label='Early vowel' if not n else None); ax.plot(x, a[:, 1], '.', ms=4, color='#c2410c', label='Middle' if not n else None); n += len(a); ax.axvline(n + .5, color='0.85', lw=1); ax.text(x[0], ax.get_ylim()[1], p.capitalize(), va='bottom', fontsize=9)
        ax.axhline(0, color='0.8', lw=1); ax.set(xlabel='Trial', ylabel='Change opposed to the shift (% of shift)'); ax.legend(frameon=False)
    fig.savefig(out / 'response.png', dpi=150); plt.close(fig)

def main(a=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('session'); p.add_argument('--out'); p.add_argument('--model'); p.add_argument('--formants', choices=['harmonic', 'online', 'praat'], default='harmonic'); p.add_argument('--boot', type=int, default=200); p.add_argument('--no-figure', action='store_true'); a = p.parse_args(a)
    S = Session(a.session); d = S.info['design']; cond = d['conditions'] if d['kind'] == 'within' else [d['shift']]; method = a.formants
    if method != 'online' and not S.has_sound(): print('This session holds no sound; the live tracks of the page are used.', file=sys.stderr); method = 'online'
    if method == 'praat':
        try: import parselmouth                                            # noqa: F401
        except ImportError: print('praat-parselmouth is not installed; the tracks of the page are used.', file=sys.stderr); method = 'online'
    which = 'f0' if any(c['cents'] for c in cond) and not any(c['f1'] or c['f2'] for c in cond) else 'f1' if any(c['f1'] for c in cond) else 'f2'
    if d.get('toward'): which = 'f1 and f2'
    # Pitch is analyzed as a ratio, so that the same formula holds.
    shift_of = (lambda t: 2 ** (t['pitch_shift_cents'] / 1200) - 1) if which == 'f0' else (lambda t: t[f'{which}_shift'])
    R = dict(participant=S.info['participant'], measure=which, tracks=method, processing_delay_ms=S.info['processingDelayMs'], device_round_trip_ms=(S.info.get('deviceDelay') or {}).get('medianMs'), recordings=len(S.trials), used=len(S.valid()))
    if d['kind'] == 'within': R['E1'] = within_vector(S, method, a.boot) if d.get('toward') else within(S, which, shift_of, method, a.boot)
    else: R['E2'] = sustained(S, which, shift_of, method)
    if a.model and d.get('toward'): print('The model file holds shifts of F1 only, so it is not compared.', file=sys.stderr)
    elif a.model: R['comparison'] = compare(R, a.model, 'E1' if 'E1' in R else 'E2')
    if a.out:
        out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True); json.dump(R, open(out / 'measures.json', 'w'), indent=1)
        if not a.no_figure: figure(R, S, out, a.model)
    return R

def show(R):
    print({k: v for k, v in R.items() if k not in ('E1', 'E2', 'comparison')})
    for k, v in R.get('E1', {}).items():
        if isinstance(v, dict): print(k, {a: (np.round(b, 1).tolist() if isinstance(b, float) else {c: np.round(q, 1).tolist() for c, q in b.items()} if isinstance(b, dict) else b) for a, b in v.items() if a != 'curve'})
    if 'E2' in R: print({k: v for k, v in R['E2'].items() if k in ('n_hold', 'baseline_sd', 'adaptation', 'aftereffect', 'washout_end', 'fit', 'probes')})
    if 'comparison' in R: print(json.dumps(R['comparison']))
if __name__ == '__main__': show(main())
