"""Film and model side by side: the film with its own sound, then the same pictures with the model's sound. The model's sound
comes from the vocal fold model; the traces are its control signals and the F0 that results."""
import sys, pathlib, subprocess; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from film.compare_sound import *; import cv2, soundfile as sf; from film.audio import ITEMS; from film.voice_fit import sentences; from film.velum_fit import port_area
from multiprocessing import get_context; an = KNS; INK = (40, 40, 40)
def draw(x, xf, vel, S=62, W=560, H=420):
    im = np.full((H, W, 3), 250, 'u1'); P = lambda q: ((np.asarray(q) - [-4.7, 0]) * [S * .78, -S * .78] + [40, 190]).astype('i4'); k = S * .78; O, In = outline(x, an); cv2.polylines(im, [P(O)], False, (60, 60, 60), 3, cv2.LINE_AA); cv2.polylines(im, [P(In)], False, (60, 60, 200), 3, cv2.LINE_AA); a = np.radians(np.arange(95, 200, 4)); r = an.body_r
    c = np.array(tongue(jnp.array(np.r_[xf, 0, 0, 0]), an)[0]); cv2.polylines(im, [P(np.c_[c[0] + r * np.cos(a), c[1] + r * np.sin(a)])], False, (60, 150, 40), 1, cv2.LINE_AA); s = .35 + x[0] - x[6] - x[5]; ul = 1.35 - x[5]; ll = ul - max(s, 0); p = .5 * x[7]
    for y, up in ((ul, 1), (ll, -1)): cv2.ellipse(im, tuple(P([4.75 + p, y + up * .42]).tolist()), (int(.42 * k), int(.42 * k)), 0, 0, 360, (90, 110, 210), 2, cv2.LINE_AA)
    cv2.line(im, tuple(P([4.0, 2.5]).tolist()), tuple(P([4.05, 1.6]).tolist()), (120, 120, 120), 5); cv2.line(im, tuple(P([3.75, .5 - x[0]]).tolist()), tuple(P([3.95, 1.55 - x[0]]).tolist()), (120, 120, 120), 5); cv2.putText(im, 'velum ' + ('open' if vel > .05 else 'closed'), (300, 400), 0, .6, INK, 1, cv2.LINE_AA); return im
def traces(q, T, c, p, f0, W=560, H=140):
    im = np.full((H, W, 3), 250, 'u1'); X = 130 + (W - 150) * np.arange(T) / T
    for n, (v, lo, hi, nm, col) in enumerate(((p, 0, 12, 'lung pressure', (180, 110, 30)), (c, 0, .6, 'cricothyroid', (30, 130, 220)), (f0, 70, 180, 'F0', INK))): y = 42 + 44 * n - 34 * np.clip((v - lo) / (hi - lo), 0, 1); cv2.polylines(im, [np.c_[X, y].astype('i4')], False, col, 2, cv2.LINE_AA); cv2.putText(im, nm, (6, 36 + 44 * n), 0, .45, INK, 1, cv2.LINE_AA)
    return im, X
def one(a):
    q, n, d = a; I = np.load(f'{DATA}/I.npy', mmap_mode='r'); T = cut(q); x = q['x'][:T].copy(); vel = port_area(q['t0'] + np.arange(T) * .005, q['lag']); r = dict(q); s, c, p, fl = render_folds(q, PF, True); org = ref(q['t0'], len(s)); s = s / (np.sqrt((s ** 2).mean()) + 1e-9) * np.sqrt((org ** 2).mean()); t, f, v = f0_track(s, FS, .04, T * .005 - .04); f0 = np.interp(np.arange(T) * .005, t, f); tr, X = traces(q, T, c, p, f0); dur = len(org) / FS; nf = int(round((dur + .25) * 30)); vw = cv2.VideoWriter(f'{d}/{n:02d}.avi', cv2.VideoWriter_fourcc(*'MJPG'), 30, (1200, 560)); au = []; F = []
    for i in range(nf):
        tt = min(i / 30, dur - .01); k = int(round((q['t0'] + tt - q['lag']) * 30)); fr = cv2.cvtColor(cv2.resize((np.clip(np.array(I[k]), 0, 1) * 255).astype('u1')[0:330, 40:420], (640, 556)), cv2.COLOR_GRAY2BGR); j = min(int(tt / .005), T - 1); im = np.full((560, 1200, 3), 250, 'u1'); im[2:558, :640] = fr; im[:420, 640:] = draw(x[j], q['film'][j], vel[j]); im[420:, 640:] = tr; cv2.line(im, (640 + int(X[j]), 424), (640 + int(X[j]), 556), (160, 160, 160), 1); F.append(im)
    for nm, z in (('film', org), ('model', s)):
        for im in F: im = im.copy(); cv2.putText(im, 'Sound: ' + nm, (660, 30), 0, .7, INK, 2, cv2.LINE_AA); cv2.putText(im, q['name'].capitalize() if q['name'].startswith('sent') else 'Item %d' % (ITEMS.index(q['name']) + 1), (1040, 30), 0, .7, INK, 2, cv2.LINE_AA); vw.write(im)
        w = int(round(nf / 30 * FS)); au.append(np.r_[z, np.zeros(max(w - len(z), 0))][:w])
    vw.release(); return np.concatenate(au)
if __name__ == '__main__':
    d = pathlib.Path(f'{DATA}/rend'); d.mkdir(exist_ok=True); Q = sentences() + sorted(items(), key=lambda q: ITEMS.index(q['name']))
    with get_context('spawn').Pool(4) as p: A = p.map(one, [(q, n, str(d)) for n, q in enumerate(Q)], chunksize=1)
    a = np.concatenate(A); sf.write(d / 'a.wav', a / np.abs(a).max() * .9, FS); (d / 'l.txt').write_text(''.join(f"file '{n:02d}.avi'\n" for n in range(len(Q)))); subprocess.run(['ffmpeg', '-v', 'error', '-y', '-f', 'concat', '-safe', '0', '-i', str(d / 'l.txt'), '-i', str(d / 'a.wav'), '-c:v', 'libx264', '-preset', 'veryfast', '-pix_fmt', 'yuv420p', '-crf', '24', '-c:a', 'aac', '-shortest', sys.argv[1]], check=True)
