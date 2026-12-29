"""The traced outlines drawn on the film itself, with a spectrogram, item and phone labels, and event marks. Sound is moved to match
the picture item by item. overlay.py OUT.mp4 | overlay.py --slow OUT.mp4 (the two sentences at half speed) | overlay.py --sheet OUT.png"""
import sys, pathlib, json, subprocess; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2, soundfile as sf; from scipy import signal; from scipy.ndimage import median_filter; from film.audio import load
S0 = 48; FPS = 30.00517; Z = 2; W, H = 960, 720; CW, CH = 1280, 960
COL = {'Jaw': (0, 215, 255), 'Lips and chin': (203, 100, 255), 'Tongue surface': (90, 230, 90), 'Hard palate': (240, 240, 120), 'Velum': (255, 190, 60), 'Rear pharyngeal wall': (0, 140, 255), 'Epiglottis': (255, 140, 200), 'Larynx': (90, 90, 255), 'Glottis, white (from average)': (255, 255, 255), 'Hyoid': (170, 200, 120)}
KEYC = {'Glottis, white (from average)': (0, 0, 0)}
R = np.load(f'{DATA}/rigid.npz'); S = np.load(f'{DATA}/soft.npz'); BODY = np.load(f'{DATA}/body.npz'); FEAT = np.load(f'{DATA}/features.npz'); VEL = np.load(f'{DATA}/velum.npz'); LIP = np.load(f'{DATA}/lower_lip.npz'); N = len(BODY['c']); REF = np.array([335., 70.])
Ui = median_filter(R['Uinc'][S0:S0 + N], (3, 1)); TH = np.radians(median_filter(R['hrot'][S0:S0 + N], 5))
def raw(P, k): d = np.asarray(P, float) - REF; c, q = np.cos(TH[k]), np.sin(TH[k]); return np.c_[c * d[:, 0] - q * d[:, 1], q * d[:, 0] + c * d[:, 1]] + Ui[k]
# mandible outline read once from the reference frame (100) and moved rigidly with the tracked jaw
JAW = np.array([(312, 90), (322, 88), (320, 100), (313, 116), (307, 131), (304, 150), (303, 165), (305, 184), (301, 198), (290, 203), (270, 201), (250, 196), (235, 188), (220, 178), (205, 167), (190, 156), (172, 148)], float)
from film.jaw_exact import mat
JP = np.load(f'{DATA}/jaw_exact.npz')['p']; _h = lambda k: np.vstack([mat(JP[k], None)[:2], [0, 0, 1]]); _c, _s = np.cos(TH[52]), np.sin(TH[52]); _d = JAW - Ui[52]; J0 = np.c_[_c * _d[:, 0] + _s * _d[:, 1], -_s * _d[:, 0] + _c * _d[:, 1]] + REF
def jaw(k): return ((_h(k) @ np.linalg.inv(_h(52))) @ np.c_[J0, np.ones(len(J0))].T).T[:, :2]      # one drawn shape, moved with the jaw's position in each single frame; head-aligned pixels like the other parts
def timeline():
    """Labels on the picture's clock and the sound delay at each picture time."""
    from film.sentences import SEG, EV, LAG_S; from film.fit_sentences import LAGS; lab, ev, hid, K = [], [], [], []
    for e, l in zip(EV, LAG_S):
        v = e['voiced']; a, b = v[0][0] * .001 - l, e['v_off'] * .001 - l; end = b
        for k, nm in (('clo', 'closure'), ('clo2', 'closure'), ('nc', 'closure'), ('burst', 'burst'), ('burst2', 'burst'), ('v_on', 'vowel onset')):
            if e.get(k): ev.append((e[k] * .001 - l, nm))
        n = e['item'].replace("'", ''); cvc = len(n) == 3 and n[1] != 'ə' and n[0] == 'h' and n[2] in 'ptk'
        if 'burst2' in e: end = e['burst2'] * .001 - l + .05
        if e.get('clo') and any(c in n[2:3] for c in 'tdnsz'): hid.append((e['clo'] * .001 - l, (e['burst'] or e['v_on']) * .001 - l) if e.get('burst') else (e['clo'] * .001 - l, e['v_on'] * .001 - l))
        if n[2:3] == 'n' and len(n) == 4: hid.append((e['nc'] * .001 - l, e['nr'] * .001 - l))
        if n[2:3] == 'z': hid.append((e['con'] * .001 - l, e['v_on'] * .001 - l))
        if n[-1] in 'tn' and (cvc or len(n) == 5): hid.append((e['clo2'] * .001 - l, e['burst2'] * .001 - l) if 'clo2' in e else (e['nc'] * .001 - l, b))
        lab.append((a - .12, end, e['item'])); K += [(a - .15, l), (end + .1, l)]
    for i, l in ((0, LAGS[0]), (1, LAGS[1])):
        K += [(SEG[i][0][1] - l - .15, float(l.at(SEG[i][0][1]))), (SEG[i][0][1] - l, float(l.at(SEG[i][0][1]))), (SEG[i][-1][2] - l, float(l.at(SEG[i][-1][2]))), (SEG[i][-1][2] - l + .1, float(l.at(SEG[i][-1][2])))]
        for p, a, b in SEG[i]:
            lab.append((a - l, b - l, p.replace('+', '')) if not p.endswith('+') else (a - l, b - l, ''))
            if p.endswith('+'): ev.append((a - l, 'burst'))
            elif p in 'ptkbdg': ev.append((a - l, 'closure'))
            if p in ('t', 'd', 'n', 's', 'z'): hid.append((a - l, b - l))
    K = np.array(sorted(K)); return lab, sorted(ev), hid, K
LAB, EVT, HID, K = timeline(); lagf = lambda t: np.interp(t, K[:, 0], K[:, 1])
SENT = [("Why did Ken set the soggy net on top of his deck?", 46.9, 51.3), ("I have put blood on her two clean yellow shoes.", 52.0, 55.9)]
def sound(fs=44100):
    Y, f = load(); t = np.arange(int(1741 / FPS * fs)) / fs; return np.interp(t + lagf(t), np.arange(len(Y)) / f, Y), fs
PXS = 420; SH = 100; TH_ = 46
def spec_image():
    y, fs = sound(16000); f, t, Q = signal.stft(y, fs, nperseg=128, noverlap=128 - 16, nfft=512, boundary=None); D = 20 * np.log10(np.abs(Q[f <= 5500]) + 1e-6); v = np.percentile(D, 99.7); D = np.clip((D - v + 55) / 55, 0, 1); im = (255 - 235 * D[::-1]).astype('u1'); return cv2.resize(im, (int(58.03 * PXS), SH), interpolation=cv2.INTER_AREA)
from PIL import Image, ImageDraw, ImageFont
import matplotlib; FT_ = pathlib.Path(matplotlib.get_data_path()) / 'fonts/ttf/DejaVuSans.ttf'; F_ = {s: ImageFont.truetype(str(FT_), s) for s in (15, 17, 20, 26)}
def resample(P):
    q = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; n = max(int(q[-1] / 2.5) // 2 * 2 + 2, 2); u = np.linspace(0, q[-1], n); return np.c_[np.interp(u, q, P[:, 0]), np.interp(u, q, P[:, 1])]
import film.outline as OUT; OPEN = OUT.port(); HGT = -OUT.LARX[:, 1] / 28 * 10; HGT = HGT - np.median(HGT); LGAP = __import__('film.track_lip_outline', fromlist=['opening']).opening(OUT.Q['Z'], OUT.Q['L'])[0]
def dashed(im, P, c, th, on):
    P = np.round(np.asarray(P) * 8).astype('i4')
    if on: cv2.polylines(im, [P], False, c, th, cv2.LINE_AA, 3); return
    for i in range(0, len(P) - 1, 2): cv2.line(im, tuple(P[i].tolist()), tuple(P[i + 1].tolist()), c, th, cv2.LINE_AA, 3)
CL = cv2.createCLAHE(2.0, (6, 5)); SCORE = np.percentile(BODY['c'][:, 2], 6)
def clear(I, f):
    """The film frame, with the combined frame of film/steady.py in its place where that covers it."""
    a = np.array(I[f], 'f4'); k = f - S0
    if not 0 <= k < N: return a
    S = np.load(f'{DATA}/steady.npy', mmap_mode='r'); q = np.array([[0, 0], [400, 0], [0, 300]], 'f4'); W = cv2.getAffineTransform(q, np.asarray(raw(q, k), 'f4')); h, w = a.shape; m = np.zeros(S[k].shape, 'f4'); m[8:-8, 8:-8] = 1; m = cv2.GaussianBlur(cv2.warpAffine(m, W, (w, h)), (0, 0), 3); return a * (1 - m) + m * cv2.warpAffine(np.array(S[k]), W, (w, h), borderMode=cv2.BORDER_REPLICATE)
def frame(I, SP, f):
    """One composed frame for film frame f (0-based)."""
    t = f / FPS; im = cv2.cvtColor(cv2.resize((np.clip(clear(I, f), 0, 1) * 255).astype('u1'), (W, H), interpolation=cv2.INTER_CUBIC), cv2.COLOR_GRAY2BGR); im = cv2.cvtColor(cv2.addWeighted(CL.apply(im[..., 0]), .6, im[..., 0], .4, 0), cv2.COLOR_GRAY2BGR); k = f - S0; ok = 0 <= k < N; note = {}
    if ok:
        z = lambda P: (np.asarray(P) + .5) * Z; dashed(im, z(raw(jaw(k), k)), COL['Jaw'], 2, R['cc'][f] > .9)
        for nm, P, seen in OUT.parts(k):
            P = raw(P, k); v = np.broadcast_to(np.asarray(seen, bool), (len(P),)) if np.ndim(seen) else np.full(len(P), bool(seen)); th = 3 if nm in ('Tongue surface', 'Lips and chin') else 2; i = 0
            while i < len(P) - 1:                                   # runs of seen and inferred points
                j = i + 1
                while j < len(P) - 1 and v[j] == v[i]: j += 1
                dashed(im, z(resample(P[i:j + 1])) if not v[i] else z(P[i:j + 1]), COL[nm], th, bool(v[i])); i = j
        h = z(raw(OUT.HYO['xy'][k][None].astype(float), k))[0]; g = OUT.HYO['score'][k] > .7; note['Hyoid'] = g; cv2.drawMarker(im, tuple(np.round(h).astype(int).tolist()), COL['Hyoid'], cv2.MARKER_CROSS, 18, 2, cv2.LINE_AA) if g else cv2.circle(im, tuple(np.round(h).astype(int).tolist()), 8, COL['Hyoid'], 1, cv2.LINE_AA)
        note['Velum'] = 'port open' if OPEN[k] >= .10 else 'port uncertain' if OPEN[k] >= .03 else 'port shut'          # most obstruents read 0
        tip = any(a <= t <= b for a, b in HID)
    full = np.full((CH, CW, 3), 250, 'u1'); full[:H, :W] = im; x0 = int(t * PXS) - 620; y0 = 728; seg = np.full((SH, 1240), 245, 'u1'); a, b = max(x0, 0), min(x0 + 1240, SP.shape[1]); seg[:, a - x0:b - x0] = SP[:, a:b]; full[y0:y0 + SH, 20:1260] = seg[..., None]; X = lambda s: int(20 + s * PXS - x0)
    EC = {'closure': (200, 90, 30), 'burst': (40, 40, 220), 'vowel onset': (40, 150, 40)}
    for s, nm in EVT:
        if 20 < X(s) < 1260: cv2.line(full, (X(s), y0), (X(s), y0 + SH), EC[nm], 2, cv2.LINE_AA)
    f0 = max(int((x0 / PXS) * FPS) - S0, 0); f1 = min(int(((x0 + 1240) / PXS) * FPS) - S0 + 1, N)          # strips: larynx height and lip opening
    for q, (nm, v, lo, hi, c) in enumerate((('Larynx height', HGT, -6, 8, COL['Larynx']), ('Lip opening', np.maximum(LGAP, 0) * 10, 0, 16, COL['Lips and chin']))):
        yb = y0 + SH + 34 + q * (TH_ + 2)
        if f1 - f0 > 1: j = np.arange(f0, f1); xs = np.array([X((i + S0) / FPS) for i in j]); ys = yb + TH_ - 4 - (np.clip((v[j] - lo) / (hi - lo), 0, 1) * (TH_ - 8)).astype(int); g = (xs > 20) & (xs < 1260); cv2.polylines(full, [np.c_[xs, ys][g].astype('i4')], False, c, 2, cv2.LINE_AA)
    cv2.line(full, (640, y0 - 6), (640, CH - 24), (0, 0, 0), 2); pil = Image.fromarray(full[..., ::-1]); d = ImageDraw.Draw(pil)
    for a, b, p in LAB:
        if p and X(b) > 20 and X(a) < 1260: m = np.clip((X(a) + X(b)) / 2, 30, 1250); d.text((m, y0 + SH + 4), p, font=F_[17], fill=(0, 0, 0) if a <= t < b else (120, 120, 120), anchor='ma')
    now = [p for a, b, p in LAB if a <= t < b and p]; sen = [q for q, a, b in SENT if a <= t <= b]; it = [i for i, (a, b, p) in enumerate(LAB[:31]) if a <= t < b]
    d.text((980, 18), sen[0] if False else (f'Item {it[0] + 1}: {now[0]}' if it else ('Sentence ' + str(1 + (t > 51.6)) if sen else '')), font=F_[26], fill=(0, 0, 0)); y = 64
    if sen: pass
    for nm, c in COL.items():
        s = '' if not ok else ('' if note.get(nm, True) else 'uncertain'); s = note[nm] if ok and nm == 'Velum' else s; d.line([(980, y + 10), (1010, y + 10)], fill=KEYC.get(nm, c)[::-1], width=4); d.text((1020, y), nm + (f': {s}' if s else ''), font=F_[17], fill=(0, 0, 0)); y += 30
    for q, (nm, v) in enumerate((('Larynx height', HGT), ('Lip opening', np.maximum(LGAP, 0) * 10))): d.text((24, y0 + SH + 32 + q * (TH_ + 2)), nm + (f' {v[k]:+.0f} mm' if ok and q == 0 else f' {v[k]:.0f} mm' if ok else ''), font=F_[15], fill=(60, 60, 60))
    y += 8; d.text((980, y), 'Dashed: inferred, not seen\nin this frame.', font=F_[15], fill=(70, 70, 70)); y += 52
    if not ok: d.text((980, y), 'Not traced', font=F_[17], fill=(190, 30, 30))
    y += 40
    for nm, c in EC.items(): d.line([(980, y + 10), (1010, y + 10)], fill=c[::-1], width=3); d.text((1020, y), nm.capitalize(), font=F_[17], fill=(0, 0, 0)); y += 28
    d.text((980, 560), f'Film frame {f}\n{t:.2f} s\nSound moved {-1000 * lagf(t):+.0f} ms\nto match the picture', font=F_[15], fill=(70, 70, 70)); d.text((980, 660), 'Traces of the film,\nnot model output. Picture:\nframe combined with neighbors', font=F_[15], fill=(70, 70, 70)); return np.array(pil)[..., ::-1]
def block(a):
    fr, out, rep = a; I = np.load(f'{DATA}/I.npy', mmap_mode='r'); SP = spec_image(); v = cv2.VideoWriter(out, cv2.VideoWriter_fourcc(*'MJPG'), 30, (CW, CH)); v.set(cv2.VIDEOWRITER_PROP_QUALITY, 95)
    for f in fr:
        im = frame(I, SP, f)
        for _ in range(rep): v.write(im)
    v.release(); return out
def stretch(y, r=2, n=1764, h=441):
    """Half speed at the same pitch: overlapped segments, each shifted to best match the one before."""
    w = np.hanning(n); L = int(len(y) * r) + n; o = np.zeros(L); g = np.zeros(L); prev = None; k = 0
    while True:
        a = int(k * h / r)
        if a + n + 400 > len(y) or k * h + n > L: break
        if prev is not None: s = np.arange(0, 400, 4); c = [prev @ y[a + j:a + j + n] / (np.linalg.norm(y[a + j:a + j + n]) + 1e-6) for j in s]; a += int(s[np.argmax(c)])
        o[k * h:k * h + n] += w * y[a:a + n]; g[k * h:k * h + n] += w; b = a + h; prev = y[b:b + n] if b + n <= len(y) else None; k += 1
    return o / np.maximum(g, .1)
def make(frames, audio, fs, out, rep=1):
    from multiprocessing import get_context
    d = pathlib.Path(f'{DATA}/ov_{pathlib.Path(out).stem}'); d.mkdir(exist_ok=True); B = [(list(b), f'{d}/{i:02d}.avi', rep) for i, b in enumerate(np.array_split(frames, 12))]
    with get_context('spawn').Pool(4) as p: L = p.map(block, B, chunksize=1)
    sf.write(d / 'a.wav', audio / np.abs(audio).max() * .9, fs); (d / 'l.txt').write_text(''.join(f"file '{pathlib.Path(x).name}'\n" for x in L)); subprocess.run(['ffmpeg', '-v', 'error', '-y', '-f', 'concat', '-safe', '0', '-r', '30', '-i', str(d / 'l.txt'), '-i', str(d / 'a.wav'), '-c:v', 'libx264', '-preset', 'fast', '-crf', '23', '-pix_fmt', 'yuv420p', '-c:a', 'aac', '-b:a', '160k', '-movflags', '+faststart', '-shortest', out], check=True)
if __name__ == '__main__':
    if sys.argv[1] == '--sheet':
        I = np.load(f'{DATA}/I.npy', mmap_mode='r'); SP = spec_image(); fr = [int(x) for x in sys.argv[3].split(',')]; T = [frame(I, SP, f)[:H, 60:W] for f in fr]; T = [cv2.putText(x.copy(), str(f), (20, 40), 0, 1, (0, 255, 255), 2) for x, f in zip(T, fr)]; n = 4; T += [T[0] * 0] * (-len(T) % n); cv2.imwrite(sys.argv[2], cv2.resize(np.vstack([np.hstack(T[i:i + n]) for i in range(0, len(T), n)]), None, fx=.52, fy=.52, interpolation=cv2.INTER_AREA))
    elif sys.argv[1] == '--full': I = np.load(f'{DATA}/I.npy', mmap_mode='r'); cv2.imwrite(sys.argv[2], frame(I, spec_image(), int(sys.argv[3])))
    elif sys.argv[1] == '--slow':
        y, fs = sound(); fr = np.concatenate([np.arange(int(a * FPS), int(b * FPS)) for _, a, b in SENT]); au = np.concatenate([stretch(y[int(a / FPS * fs):int(b / FPS * fs)])[:int(round((b - a) / 30 * 2 * fs))] for a, b in ((int(a * FPS), int(b * FPS)) for _, a, b in SENT)]); make(fr, au, fs, sys.argv[2], 2)
    else: y, fs = sound(); make(np.arange(1741), y, fs, sys.argv[1])
