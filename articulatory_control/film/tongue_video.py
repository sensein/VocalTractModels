"""The two sentences with the deformable tongue: film frames with the traced tongue and the model's, muscle activations, and three sounds in turn (recording, model with commands
fitted to the film, model with target regions learned from the single words). tongue_video.py OUT.mp4 (stays out of the repository because it shows the film)"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); OUTF = sys.argv[1]; sys.argv = sys.argv[:1] + ['none']
from film.compare_video import *; from film.regions import surface, NT, TS, f4; from film.compare_sound import ref, FS; import soundfile as sf
PAN = [('Commands fitted to the film', 'commands fit'), ('Target regions from single words', 'regions')]
def one(I, k, P, V, nm, lab, snd):
    x0, y0, x1, y1 = BX; f = k + S0; g = CL.apply((np.clip(np.array(I[f]), 0, 1) * 255).astype('u1'))[y0:y1, x0:x1]; im = cv2.cvtColor(cv2.resize(g, None, fx=Z2, fy=Z2, interpolation=cv2.INTER_CUBIC), cv2.COLOR_GRAY2BGR); z = lambda P: np.round((raw(P, k) - [x0, y0] + .5) * Z2 * 16).astype('i4')
    for q, c, w in ((OUT.HARD, (200, 200, 120), 1), (np.vstack([OUT.TP[k][:OUT.NT[k]], OUT.UNDER[k][1:]]), YEL, 1), (P * [28, -28] + [223, 115], BLUE, 2)): cv2.polylines(im, [z(q)], False, c, w, cv2.LINE_AA, 4)
    bar = np.full((150, im.shape[1], 3), 250, 'u1')
    for i, (s, v) in enumerate(zip(TS, V)): X = 14 + i * 51; h = int(v * 200); cv2.rectangle(bar, (X, 120 - min(h, 105)), (X + 32, 120), BLUE, -1); cv2.putText(bar, s, (X, 138), 0, .42, (60, 60, 60), 1, cv2.LINE_AA)
    cv2.line(bar, (10, 120 - 100), (im.shape[1] - 10, 120 - 100), (215, 215, 215), 1); cv2.putText(bar, '50% activation', (im.shape[1] - 118, 14), 0, .42, (120, 120, 120), 1, cv2.LINE_AA); cv2.putText(im, nm, (12, 28), 0, .7, (255, 255, 255), 2, cv2.LINE_AA); return np.vstack([im, bar])
if __name__ == '__main__':
    I = np.load(f'{DATA}/I.npy', mmap_mode='r'); fr, au = [], []
    for si in (0, 1):
        R = [pickle.load(open(f'{DATA}/tongue_sound/{si}_{s}.pkl', 'rb')) for _, s in PAN]; q0 = R[0]['q']; n = len(R[0]['s']); S_ = [np.array(jax.vmap(surface)(f4(r['q']['z']))) for r in R]; K = pickle.load(open(f'{DATA}/regions_sentence{si}_1.0_0.05.pkl', 'rb')); tc = K['case']['t0'] + np.arange(len(K['case']['y'])) * .005; Vs = [K['keep'][m]['V'] for m in ('a command for every segment (from the film)', 'regions, planned ahead, smallest movement of the surface')]; r = ref(q0['t0'], n); nf = int(n / FS * 30); pics = []
        for i in range(nf):
            t = q0['t0'] + i / 30; k = int(round((t - LAGS[si]) * FPS)) - S0; j = min(int(i / 30 / .005), len(S_[0]) - 1); w = min(max(int(np.searchsorted(tc, t)), 0), len(tc) - 1); lab = label(k); P2 = np.hstack([one(I, k, S[j], V[w][:12], nm, lab, '') for S, V, (nm, _) in zip(S_, Vs, PAN)]); pics.append((P2, lab))
        for nm, s in (('film', r), ('model, commands fitted to the film', R[0]['s']), ('model, target regions from single words', R[1]['s'])):
            for P2, lab in pics:
                b = Image.fromarray(np.full((44, P2.shape[1], 3), 250, 'u1')); d = ImageDraw.Draw(b); d.text((12, 11), f'Sound: {nm}.   Green: traced tongue. Orange: model.', font=F_[17], fill=(60, 60, 60)); d.text((P2.shape[1] - 14, 7), lab, font=F_[26], fill=(0, 0, 0), anchor='ra'); v = np.vstack([P2, np.array(b)]); fr.append(v[:v.shape[0] // 2 * 2, :v.shape[1] // 2 * 2])
            y = np.zeros(int(round(nf / 30 * FS))); y[:min(n, len(y))] = s[:len(y)] / np.sqrt((s ** 2).mean()); au.append(y)
    a = np.concatenate(au); sf.write('/tmp/tv.wav', a / abs(a).max() * .9, FS); s = fr[0].shape; p = subprocess.Popen(['ffmpeg', '-v', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'bgr24', '-s', f'{s[1]}x{s[0]}', '-r', '30', '-i', '-', '-i', '/tmp/tv.wav', '-c:v', 'libx264', '-preset', 'fast', '-crf', '21', '-pix_fmt', 'yuv420p', '-c:a', 'aac', '-b:a', '160k', '-movflags', '+faststart', OUTF], stdin=subprocess.PIPE); [p.stdin.write(np.ascontiguousarray(f).tobytes()) for f in fr]; p.stdin.close(); p.wait()
    cv2.imwrite('/tmp/tv.png', np.vstack([fr[40], fr[75]]))
