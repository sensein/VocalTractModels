"""Film and model side by side, with the film's sound and the model's sound."""
import sys, pathlib, pickle, subprocess; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2, soundfile as sf
from vt.synth import *; from film.audio import load, ITEMS
import json
st = pickle.load(open(f'{DATA}/fit_film.pkl', 'rb')); Y, fs = load(); I = np.load(f'{DATA}/I.npy', mmap_mode='r'); R = np.load(f'{DATA}/rigid.npz'); an = KNS
def f0track(t):
    from film.events import autocorr_voicing
    global _f
    try: _f
    except NameError: r, _f0 = autocorr_voicing(Y, fs, int(len(Y) / fs * 1000)); _f = np.where((r > .6), _f0, np.nan); ok = np.where(np.isfinite(_f))[0]; _f = np.interp(np.arange(len(_f)), ok, _f[ok]); from scipy.ndimage import median_filter; _f = median_filter(_f, 41)
    return np.clip(_f[np.clip((t * 1000).astype(int), 0, len(_f) - 1)], 75, 170)
def draw(x, xf, S=62, W=560, H=560):
    im = np.full((H, W, 3), 250, 'u1'); P = lambda q: ((np.asarray(q) - [-4.7, 0]) * [S, -S] + [10, 250]).astype('i4')
    O, In = outline(x, an); cv2.polylines(im, [P(O)], False, (60, 60, 60), 3, cv2.LINE_AA)
    cv2.polylines(im, [P(In)], False, (60, 60, 200), 3, cv2.LINE_AA)
    r = an.body_r; a = np.radians(np.arange(95, 200, 4))
    if xf is not None:
        c, _ = tongue(jnp.array(np.r_[xf, 0, 0, 0]), an); c = np.array(c); cv2.polylines(im, [P(np.c_[c[0] + r * np.cos(a), c[1] + r * np.sin(a)])], False, (60, 150, 40), 1, cv2.LINE_AA)
    s = .35 + x[0] - x[6] - x[5]; ul = 1.35 - x[5]; ll = ul - max(s, 0); p = .5 * x[7]
    for y, up in ((ul, 1), (ll, -1)): cv2.ellipse(im, tuple(P([4.75 + p, y + up * .42]).tolist()), (int(.42 * S), int(.42 * S)), 0, 0, 360, (90, 110, 210), 2, cv2.LINE_AA)
    cv2.line(im, tuple(P([4.0, 2.5]).tolist()), tuple(P([4.05, 1.6]).tolist()), (120, 120, 120), 5); cv2.line(im, tuple(P([3.75, .5 - x[0]]).tolist()), tuple(P([3.95, 1.55 - x[0]]).tolist()), (120, 120, 120), 5)
    return im
def main(out):
    d = pathlib.Path(f'{DATA}/rend'); d.mkdir(exist_ok=True); au = []; n = 0; vw = cv2.VideoWriter(str(d / 'v.mp4'), cv2.VideoWriter_fourcc(*'mp4v'), 30, (1200, 560)); gain = None
    for nm in ITEMS:
        if nm not in st: continue
        q = st[nm]; T = min(q['vend'] + 34, len(q['x'])); t = q['t0'] + np.arange(T) * .005; av = q['av'][:T] * np.clip(q['p'][:T] * 0 + 1, 0, 1); s = synth(q['x'][:T], av, q['af'][:T], q['ah'][:T], q['m'][:T], f0track(t)); org = np.interp(q['t0'] + np.arange(len(s)) / FS, np.arange(len(Y)) / fs, Y)
        s = s / (np.sqrt((s ** 2).mean()) + 1e-9) * np.sqrt((org ** 2).mean()); sp = np.zeros(int(.25 * FS)); clip = np.r_[org, sp, s, sp]; q['syn'] = s; q['org'] = org; dur = len(org) / FS
        for rep in (0, 1):
            nf = int(round((dur + .25) * 30))
            for i in range(nf):
                tt = min(i / 30, dur - .01); k = int(round((q['t0'] + tt - q['lag']) * 30)); fr = (np.clip(np.array(I[k]), 0, 1) * 255).astype('u1'); fr = cv2.cvtColor(cv2.resize(fr[0:330, 40:420], (640, 556)), cv2.COLOR_GRAY2BGR); j = min(int(tt / .005), T - 1); im = np.full((560, 1200, 3), 250, 'u1'); im[2:558, :640] = fr
                im[:, 640:] = draw(q['x'][j], q['film'][j]); cv2.putText(im, 'Sound: ' + ('film' if rep == 0 else 'model'), (660, 530), 0, .8, (0, 0, 0), 2, cv2.LINE_AA); cv2.putText(im, 'Item %d' % (ITEMS.index(nm) + 1), (1050, 530), 0, .8, (0, 0, 0), 2, cv2.LINE_AA); vw.write(im)
            seg = org if rep == 0 else s; want = int(round(nf / 30 * FS)); au.append(np.r_[seg, np.zeros(max(want - len(seg), 0))][:want])
    vw.release(); a = np.concatenate(au); sf.write(d / 'a.wav', a / np.abs(a).max() * .9, FS); subprocess.run(['ffmpeg', '-v', 'error', '-y', '-i', str(d / 'v.mp4'), '-i', str(d / 'a.wav'), '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '23', '-c:a', 'aac', '-shortest', out], check=True)
    pickle.dump(st, open(f'{DATA}/fit_film_syn.pkl', 'wb'))
if __name__ == '__main__':
    if len(sys.argv) > 2:                 # sound only, for checking
        for nm in sys.argv[2].split(','):
            q = st[nm]; T = min(q['vend'] + 34, len(q['x'])); t = q['t0'] + np.arange(T) * .005; q['syn'] = synth(q['x'][:T], q['av'][:T], q['af'][:T], q['ah'][:T], q['m'][:T], f0track(t)); q['org'] = np.interp(q['t0'] + np.arange(len(q['syn'])) / FS, np.arange(len(Y)) / fs, Y)
        pickle.dump(st, open(f'{DATA}/fit_film_syn.pkl', 'wb'))
    else: main(sys.argv[1])
