"""The sentences at a quarter of the speed, three views of each single film frame: earlier tongue trace, new trace, and the tongue of the model
that produces the sentence. compare_video.py OLD.pkl OUT.mp4 | --figure OLD.pkl OUT.png"""
import sys, pathlib, pickle, subprocess; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.overlay import *; from film.follow import TH as _TH, XF, path_at_frames; from vt.geometry import *; from film.fit_sentences import LAGS; from film.sentences import SEG
YEL, PINK, BLUE = (80, 255, 80), (190, 110, 255), (60, 170, 255); BX = (60, 0, 400, 260); Z2 = 1.9
def model_tongue(X):
    """Tongue surface of the model on its own gridlines, in head-aligned film pixels, up to the tip."""
    w = np.array(jax.vmap(lambda x: widths(x, KNS))(jnp.array(X))); th = np.pi - (np.arange(N_POL) + .5) / N_POL * np.pi / 2; r = -KNS.phar_x + (KNS.pal_y[0] + KNS.phar_x) * (np.arange(N_POL) + .5) / N_POL; out = []
    for x, v in zip(X, w):
        y0 = KNS.glottis_y + x[9] + KNS.epi_len; yp = y0 - y0 * (np.arange(N_PH) + .5) / N_PH; a = np.c_[KNS.phar_x + v[:N_PH], yp]; q = r - v[N_PH:N_PH + N_POL]; b = np.c_[q * np.cos(th), q * np.sin(th)]; f = v[N_PH + N_POL:N_PH + N_POL + N_FR]; t = np.array(tongue(jnp.array(x), KNS)[1]); g = XF < t[0] + .1; c = np.c_[XF, np.interp(XF, KNS.pal_x, KNS.pal_y) - f][g]; P = np.vstack([a[2:], b, c]); out.append(P * [28, -28] + [223, 115])
    return out
def views(k, old, mod, I, lab):
    f = k + S0; x0, y0, x1, y1 = BX; g = (np.clip(clear(I, f), 0, 1) * 255).astype('u1') if False else (np.clip(np.array(I[f]), 0, 1) * 255).astype('u1'); g = CL.apply(g)[y0:y1, x0:x1]; im = cv2.cvtColor(cv2.resize(g, None, fx=Z2, fy=Z2, interpolation=cv2.INTER_CUBIC), cv2.COLOR_GRAY2BGR); z = lambda P: np.round((raw(P, k) - [x0, y0] + .5) * Z2 * 16).astype('i4'); T = []
    for nm, P, c in (('Earlier trace', old['TP'][k][:old['NT'][k]], PINK), ('New trace', np.vstack([OUT.TP[k][:OUT.NT[k]], OUT.UNDER[k][1:]]), YEL), ('Model', mod.get(k), BLUE)):
        a = im.copy(); cv2.polylines(a, [z(OUT.HARD)], False, (200, 200, 120), 1, cv2.LINE_AA, 4)
        if P is not None: cv2.polylines(a, [z(P)], False, c, 2, cv2.LINE_AA, 4)
        cv2.putText(a, nm, (12, 28), 0, .75, c, 2, cv2.LINE_AA); T.append(a)
    r = np.hstack(T); bar = np.full((44, r.shape[1], 3), 250, 'u1'); p = Image.fromarray(bar); d = ImageDraw.Draw(p); d.text((12, 11), f'Film frame {f}, {f / FPS:.2f} s, a quarter of the speed. Single frames, not combined.', font=F_[17], fill=(60, 60, 60)); d.text((r.shape[1] - 14, 7), lab, font=F_[26], fill=(0, 0, 0), anchor='ra'); r = np.vstack([r, np.array(p)]); return r[: r.shape[0] // 2 * 2, : r.shape[1] // 2 * 2]
def setup(oldf):
    old = pickle.load(open(oldf, 'rb')); mod = {}; fr = []
    for i in (0, 1): q = pickle.load(open(f'{DATA}/opt_sent{i}_film.pkl', 'rb')); a, b = SEG[i][0][1] - LAGS[i], SEG[i][-1][2] - LAGS[i]; k = np.arange(int(a * FPS) - S0, int(b * FPS) - S0 + 1); mod.update(zip(k.tolist(), model_tongue(path_at_frames(q, k)))); fr.append(k)
    return old, mod, fr
def label(k): t = (k + S0) / FPS; s = [p for a, b, p in LAB[31:] if a <= t < b and p]; return s[0] if s else ''
if __name__ == '__main__':
    I = np.load(f'{DATA}/I.npy', mmap_mode='r')
    if sys.argv[1] == '--figure':
        old, mod, fr = setup(sys.argv[2]); rows = []
        for a in [int(x) for x in sys.argv[4].split(',')]: rows += [np.vstack([views(a - S0 + j, old, mod, I, label(a - S0 + j))[:-44, int(i * (BX[2] - BX[0]) * Z2):int((i + 1) * (BX[2] - BX[0]) * Z2)] for i in range(3)]) for j in range(5)]
        n = 5; cv2.imwrite(sys.argv[3], np.vstack([np.hstack(rows[i:i + n]) for i in range(0, len(rows), n)]))
    else:
        old, mod, fr = setup(sys.argv[1]); s = views(int(fr[0][0]), old, mod, I, '').shape; p = subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgr24', '-s', f'{s[1]}x{s[0]}', '-r', '30', '-i', '-', '-c:v', 'libx264', '-preset', 'fast', '-crf', '21', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', sys.argv[2]], stdin=subprocess.PIPE)
        for k in np.concatenate(fr):
            b = np.ascontiguousarray(views(int(k), old, mod, I, label(int(k)))).tobytes()
            for _ in range(4): p.stdin.write(b)
        p.stdin.close(); p.wait()
