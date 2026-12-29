"""A slow loop of one closure: the film alone, the tissue without teeth, jaw, and air, and the film with each line labeled.
loop_tip.py OUT.mp4 FIRST LAST TITLE [frames per second=6] | --figure OUT.png FRAME,... TITLE"""
import sys, pathlib, subprocess; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2; from PIL import Image, ImageDraw, ImageFont; import film.outline as O; from film.tip_motion import above_air; from film.underside import carry, CHIN
G = np.load(f'{DATA}/G.npy', mmap_mode='r'); B = (196, 340, 18, 192); S = 4; FONT = '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'; F_ = {n: ImageFont.truetype(FONT, n) for n in (17, 19, 22)}; UP, LOW, GG, BONE, PAL = (255, 176, 0), (90, 230, 110), (255, 110, 110), (190, 190, 230), (159, 216, 232)
KNOWN = cv2.GaussianBlur(cv2.erode(cv2.morphologyEx(np.load(f'{DATA}/air.npz')['seen'].astype('u1'), cv2.MORPH_CLOSE, np.ones((9, 9), 'u1')), np.ones((3, 3), 'u1')).astype('f4'), (0, 0), 1.5)          # places where the film shows air in some frame
def big(a, lo, hi): a = np.array(a, 'f4'); return cv2.cvtColor((np.clip((cv2.resize(a, None, fx=S, fy=S, interpolation=cv2.INTER_CUBIC) - lo) / (hi - lo), 0, 1) * 255).astype('u1'), cv2.COLOR_GRAY2RGB)
def px(P): return (np.asarray(P, float) - [B[0], B[2]] + .5) * S
def line(m, P, c, seen=None, w=2):
    """Solid where seen, dotted where inferred."""
    P = np.asarray(P, float); q = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; u = np.arange(0, q[-1], .5); X = px(np.c_[np.interp(u, q, P[:, 0]), np.interp(u, q, P[:, 1])]); s = np.ones(len(u), bool) if seen is None else np.interp(u, q, np.asarray(seen, float)) > .5
    for i in range(len(u) - 1):
        if s[i] or i % 7 < 3: cv2.line(m, tuple(int(v) for v in np.round(X[i] * 8)), tuple(int(v) for v in np.round(X[i + 1] * 8)), c, w, cv2.LINE_AA, 3)
def views(f, lo, hi):
    k = f - 48; g = cv2.GaussianBlur(np.array(G[k]), (0, 0), .7)[B[2]:B[3], B[0]:B[1]]; A = np.array(above_air(np.array([k]))[0])[B[2]:B[3], B[0] - 90:B[1] - 90]; w = KNOWN[B[2]:B[3], B[0] - 90:B[1] - 90]; A = A * w - .05 * (1 - w); a, b = big(g, lo, hi), big(A, -.05, .36); c = a.copy(); n = O.NT[k]; T, U, sp = O.TP[k][:n], O.UNDER[k], O.SPINE[k]; ch = carry(CHIN, k)
    for m in (b, c): line(m, O.HARD, PAL, w=1); line(m, ch, BONE, w=1); line(m, T, UP, O.EDGE[k][:n] > .25); line(m, U, LOW, O.UNDER_SEEN[k]); line(m, np.stack([U[-1], sp]), LOW, [0, 0], 1); q = px(sp); cv2.circle(m, tuple(int(v) for v in np.round(q * 8)), 6 * 8, GG, 2, cv2.LINE_AA, 3); cv2.circle(m, tuple(int(v) for v in np.round(px(T[-1]) * 8)), 5 * 8, (255, 255, 255), -1, cv2.LINE_AA, 3)
    p = Image.fromarray(c); d = ImageDraw.Draw(p); put = lambda P, t, col, dx, dy, an: d.text(tuple(px(P) + [dx, dy]), t, font=F_[17], fill=col, anchor=an, stroke_width=3, stroke_fill=(20, 20, 20)); put(T[max(n - 14, 0)], 'upper surface', UP, -20, -22, 'ms'); put(T[-1], 'tip', (255, 255, 255), 12, -10, 'ls'); put(U[7], 'underside', LOW, -14, 0, 'rm'); put(sp, 'root of the\ngenioglossus', GG, -14, -4, 'rm'); put(ch[4], 'chin', BONE, 14, 0, 'lm'); put(O.HARD[len(O.HARD) // 2], 'palate', PAL, 8, -8, 'ls'); c = np.array(p)
    gap = np.zeros((a.shape[0], 6, 3), 'u1'); T_ = np.hstack([a, gap, b, gap, c]); H = Image.new('RGB', (T_.shape[1], 42)); d = ImageDraw.Draw(H); w = a.shape[1] + 6
    for i, t in enumerate((f'Film, frame {f}', 'Tissue (black: level of air not known)', 'Lines (dotted: inferred)')): d.text((i * w + 10, 9), t, font=F_[19], fill=(240, 240, 240))
    return np.vstack([np.array(H), T_])
def levels(fr): r = np.array(G[min(fr) - 48:max(fr) - 47])[:, B[2]:B[3], B[0]:B[1]]; return np.percentile(r, [2, 98])
if __name__ == '__main__':
    if sys.argv[1] == '--figure': fr = [int(x) for x in sys.argv[3].split(',')]; cv2.imwrite(sys.argv[2], np.vstack([views(f, *levels([f])) for f in fr])[..., ::-1]); sys.exit()
    a, b = int(sys.argv[2]), int(sys.argv[3]); L = levels([a, b]); out = [views(f, *L) for f in range(a, b + 1)]; h, w = (n // 2 * 2 for n in out[0].shape[:2]); p = subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{w}x{h}', '-r', sys.argv[5] if len(sys.argv) > 5 else '6', '-i', '-', '-c:v', 'libx264', '-crf', '18', '-pix_fmt', 'yuv420p', '-r', '30', '-movflags', '+faststart', '-metadata', f'title={sys.argv[4]}', sys.argv[1]], stdin=subprocess.PIPE)
    for _ in range(4): [p.stdin.write(np.ascontiguousarray(f[:h, :w]).tobytes()) for f in out]
    p.stdin.close(); p.wait()
