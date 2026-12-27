"""The two sentences with sound computed in time (vt/timedomain.py): area function, breathing pressure, vocal fold tension, glottal opening, and velum in, sound out.
Pressure and cricothyroid activation start from film/voice_fit.py and are corrected in a few rounds until the pitch and the level of vowels follow the film's."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.sound_check import *; from vt import timedomain as td; from vt.folds import Larynx; from film.voice_fit import SPK, TA, LC
ANL = Larynx(**SPK); from scipy import ndimage
BAND = signal.butter(2, 3000, fs=FS, output='sos')          # the recording's upper limit: vowels and /s/ both fall by about 10 dB at 4.5 kHz
EQ = signal.firwin2(257, np.r_[0, np.array([150, 300, 476, 700, 952, 1200, 1511, 1904, 2400, 3023, 3809, 4800]) / 8000, 1.], 10 ** (np.r_[0, 0, 1.5, 0, -4, -1.6, .7, 4, 6.5, 2.5, 3.7, 0, -4.5, -4.5] / 20))          # what is left between the model's and the film's average spectrum in vowels: one fixed filter for both sentences, for the recording and the voice together
def band(s): return signal.fftconvolve(signal.sosfilt(BAND, s), EQ, 'same')
PLACE = dict(p='lip', b='lip', v='lip', t='tip', d='tip', n='tip', s='tip', z='tip', l='tip', k='body', g='body'); PLACE['ʃ'] = PLACE['ð'] = 'tip'; CELLS = dict(lip=slice(40, 42), tip=slice(30, 40), body=slice(21, 34)); RATE = dict(lip=80., tip=40., body=25.)          # opening speed, cm^2 per s (Stevens, 1998)
NARROW = dict(s=.09, z=.10, v=.06); NARROW['ʃ'] = .2; NARROW['ð'] = .25; FLOOR = dict(w=.20, i=.40, u=.35, j=.35, l=.30)
def limits(A, si, side=.4):
    """Smallest and largest area of each tube at each step (constrict). The place of a consonant is where the tongue's own airway is narrowest, so it depends on A."""
    q = Q_[si]; T = len(A); t = q['t0'] + np.arange(T) * .005; A = np.maximum(A - .006, 0.); fl = np.full(T, .30); S_ = SEG[si]
    for ph, a, b in S_: fl[(t >= a) & (t < b)] = FLOOR.get(ph, .30)
    lo = np.repeat(fl[:, None], A.shape[1], 1); hi = np.full(A.shape, 99.)
    for n, (ph, a, b) in enumerate(S_):
        if ph not in PLACE: continue
        pl = PLACE[ph]; c = CELLS[pl]; w = (t >= a - .005) & (t <= b + .005); j = c.start + int(np.argmin(np.sqrt(np.maximum(A[w][:, c], 1e-4)).mean(0))) if pl != 'lip' else 41; low = dict(NARROW, l=side).get(ph, 0.); r = RATE[pl]; lim = np.where(t < a, low + r * .8 * (a - t), np.where(t > b, low + r * (t - b), low)); near = (t > a - .05) & (t < b + .05)
        for k, m in ((j, 1.), (j - 1, 1.25), (j + 1, 1.25)) if pl != 'lip' else ((41, 1.), (40, 1.2)):
            if k < 42: hi[:, k] = np.where(near, np.minimum(hi[:, k], lim * m), hi[:, k])
    return np.minimum(lo, hi), hi
def constrict(A, si, side=.4):
    """The narrow places of the consonants, set by the film's sound: closed from the moment of closure to the release, opening at a usual speed, and a fixed small area in fricatives, where the contour (good to
    about 1 mm) cannot say what the area is. Elsewhere the airway stays as the tongue has it, but not narrower than vowels need. /l/ keeps passages beside the tongue: assumed, a side view cannot show them."""
    lo, hi = limits(A, si, side); return np.clip(np.maximum(A - .006, 0.), lo, hi)
WHISPER = (0, 't+', 'ə')          # the first vowel after "net" is about 20 dB weaker than the others in the film and has no clear pitch: spoken with open folds
VOICELESS = set('p t k s'.split()) | {'ʃ'}
def larynx(si, wide=.30, early=.010):
    """Glottal opening for the voiceless sounds: widest at the release of a stop or in the middle of a fricative, and shut again shortly before voicing starts in the film."""
    q = Q_[si]; T = len(q['x']); t = q['t0'] + np.arange(T) * .005; g = np.full(T, .045); S_ = SEG[si]; n = 0; g[t < S_[0][1] - .015] = .2; g[t > S_[-1][2]] = .2
    while n < len(S_):
        ph, a, b = S_[n]
        if ph in VOICELESS:
            m = n; pk = None
            while m + 1 < len(S_) and (S_[m + 1][0].rstrip('+') in VOICELESS): m += 1
            e = S_[m + 1][2] if (si, S_[m][0], S_[min(m + 1, len(S_) - 1)][0]) == WHISPER and S_[m][1] < 49.5 else S_[m][2]; rel = [x[1] for x in S_[n:m + 1] if x[0].endswith('+')]; fr = [x for x in S_[n:m + 1] if x[0] in ('s', 'ʃ')]
            if rel or fr or ph == 'p': pk = rel[-1] if rel else (min(fr[0][1] + .05, .5 * (fr[0][1] + fr[0][2])) if fr else b); a0 = a - .015 if fr or not rel else max(a, pk - .06); e1 = e - early; hold = pk if rel or not fr else max(pk, fr[0][2] - .07); up = np.clip((t - a0) / max(pk - a0, .01), 0, 1); dn = np.clip((e1 - t) / max(e1 - hold, .01), 0, 1); k = np.minimum(np.sin(np.pi / 2 * up), np.sin(np.pi / 2 * dn)); g = np.maximum(g, .045 + (wide - .045) * k * (t >= a0) * (t <= e1))
            else: g[(t > a + .005) & (t < b - .005)] = .02          # held shut
            n = m
        elif ph == 'z': g[(t >= a + (.03 if n == len(S_) - 1 else 0)) & (t < b)] = .15 if n == len(S_) - 1 else .06          # the last one has no voice in the film
        elif ph == 'v': g[(t >= a) & (t < b)] = .065
        n += 1
    return ndimage.gaussian_filter1d(g, .8)
PUSH = 130.; SLEW, GAIN = 14, .35
def push(si, rate=90.):
    """Enlarging of the throat in voiced stops (cm^3 per s), which keeps air flowing through the folds."""
    q = Q_[si]; t = q['t0'] + np.arange(len(q['x'])) * .005; return ndimage.gaussian_filter1d(sum(((t >= a) & (t < b)) * rate for p, a, b in SEG[si] if p in 'bdg') + np.zeros(len(t)), 1.)
def rigid(si): A, L = jax.vmap(lambda x: area_function(x, KNS))(jnp.array(Q_[si]['x'])); return np.array(A), np.array(L)
def slow(si, p, w=.15):
    """Breathing pressure cannot dip within one consonant: take its value in vowels, join those, and smooth over about 0.15 s."""
    q = Q_[si]; T = len(p); t = q['t0'] + np.arange(T) * .005; V = [(.5 * (a + b), np.median(p[(t > a) & (t < b)])) for ph, a, b in SEG[si] if ph in VOWELS]; x, y = np.array(V).T; y = np.interp(t, x, np.clip(y, 6., 9.)); y = ndimage.gaussian_filter1d(y, w / .005, mode='nearest'); a, b = SEG[si][0][1], SEG[si][-1][2]; return y * np.clip((t - a + .05) / .05, .03, 1) * np.clip(1 - (t - b + .02) / .15, .05, 1)
def energy(s, T): return 10 * np.log10(np.convolve(s ** 2, np.hanning(400) / 200, 'same')[::80][:T] + 1e-10)
def say(si, A=None, L=None, rounds=4, par=None, side=.4, ga=None, vel=None, seed=0, verbose=False, ctl=None, nose=None):
    q = Q_[si]; T = len(q['x']); (A, L) = rigid(si) if A is None else (A, L); A = constrict(np.asarray(A), si, side); ex = push(si, PUSH); c, p = controls(q['name']) if ctl is None else ctl; c = np.r_[c, np.full(T - len(c), c[-1])][:T]; p = np.r_[p, np.full(T - len(p), p[-1])][:T]; ga = larynx(si) if ga is None else ga; vel = q['x'][:, 8] if vel is None else vel; f = f0s(q, T); vo = q['voi'][:T] > 0; er = energy(sent(si), T); p = slow(si, p) if ctl is None else p; base = p.copy(); tk = np.arange(T) * .005; k_ = np.hanning(15); k_ /= k_.sum(); sm = lambda x, w: np.convolve(x * w, k_, 'same') / np.maximum(np.convolve(w, k_, 'same'), 1e-3)
    vw = np.zeros(T, bool); 
    for ph, a, b in SEG[si]:
        if ph in VOWELS: vw[int((a - q['t0']) / .005) + 2:int((b - q['t0']) / .005) - 2] = True
    for r in range(rounds + 1):
        y, o = td.synth(A, L, p, c, ga, vel, ANL, TA, LC, par=par, seed=seed, full=True, grow=ex, nose=nose); t, f1 = td.cycles(o[:, 5])
        if r == rounds: break
        fm = np.interp(tk, t, signal.medfilt(f1, 5)); near = np.array([np.min(abs(t - x)) < .012 for x in tk]); w = (near & vo).astype(float); ef = np.clip(np.log(f / fm), -.3, .3); c = np.clip(c + .8 * np.interp(tk, tk[w > 0], sm(ef, w)[w > 0]), 0, .8); e = energy(band(y), T); g = er - e; g = g - np.median(g[vw]); w = vw.astype(float); p = np.clip(p * 10 ** (ndimage.gaussian_filter1d(np.interp(tk, tk[vw], sm(np.clip(g, -12, 12), w)[vw]), SLEW) / 20 * GAIN), .75 * base, 1.35 * base)
        if verbose: print('round', r, 'pitch off', round(100 * np.median(abs(ef[(near & vo)])), 1), '% level off', round(np.median(abs(g[vw])), 1), 'dB; voiced share', round(near[vo].mean(), 2))
    return band(y)[:len(sent(si))], dict(o=o, c=c, p=p, A=A, L=L)
if __name__ == '__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(2) as pool: R = pool.map(say, (0, 1))
    S = [r[0] for r in R]; print('rigid tongue, sound in time', score(S)); vow = lambda p: p in VOWELS | {'l', 'w', 'j'}; print('its vowels', score([splice(i, S[i], vow) for i in (0, 1)])['estoi'], 'its consonants', score([splice(i, S[i], lambda p: not vow(p)) for i in (0, 1)])['estoi']); pickle.dump(R, open(f'{DATA}/say_rigid.pkl', 'wb'))
