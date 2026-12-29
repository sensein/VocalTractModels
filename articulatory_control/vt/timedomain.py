"""Sound from the moving vocal tract, computed in time.

The airway is a chain of short tubes: inertia of the air between their centers, compression in them, and yielding walls. The nose joins at the soft palate. Lung pressure drives air through the three-mass vocal
folds (vt/folds.py), which feel the pressure above them. So pressure builds up behind a closure, voicing dies away in it unless the walls give, the closed tract is heard through the walls, a release gives a burst
whose strength follows from pressure and opening, and the breath after it comes from the open glottis. None of these is scheduled. Noise arises where air is fast (Reynolds number above about 1,800): behind
the narrowest place, growing with the cube of the speed (Stevens, 1971), and at the glottis. The folds close along their length bit by bit (zip, cm), which softens the closing. The equations are the usual ones for lumped tubes (Flanagan, 1972; Maeda, 1982), written here and stepped explicitly (staggered in time) at 144 kHz. cgs units."""
import numpy as np, numba as nb
from scipy import signal, ndimage
from .motor import fluctuation
from .folds import posture, Larynx, RHO_A as RHO, C_A as C
MU = 1.86e-4; UP = 9; FS = 16000; SRT = UP * FS; NV = 23; STEP = .001          # NV: tube where the nose joins
NOSE_A = np.array([1.0, 1.6, 3.0, 4.0, 3.5, 2.5, 2.0, 1.8, 1.5, 1.2, .9]); NOSE_L = np.full(11, 1.0)
SET = dict(rec=1800., fric=5e-8, asp=4.5e-8, zip=.010, bite=2.5, bright=3500., hold=.6, wall=1.2, close=.004, wide=1.0, teeth=1.0, loss=1.0, nose_loss=4.0, wall_m=1.5, wall_r=1600., wall_k=1.5e5, fa=0., move=0., vary=0., puff=0.)
@nb.njit(cache=True, error_model='numpy')
def _run(P, ps, abd, A, L, D, sub, vel, n1, n1h, n2, teeth, An, Ln, nv, dt, rec, kf, kg, zp, bite, hold, close, wide, lossf, nloss, wm, wr, wk, y0, out):
    """P: fold parameters per control step; ps, abd, vel per control step; A, L areas and lengths per control step (sub samples each); n1, n2 unit noise per sample (mouth, glottis)."""
    F, N = A.shape; M = len(An); n = (F - 1) * sub; p = np.zeros(N); u = np.zeros(N + 1); q = np.zeros(M); v = np.zeros(M + 1); uw = np.zeros(N); xw = np.zeros(N); a = np.zeros(N); l = np.zeros(N); qw = np.zeros(M); xq = np.zeros(M); uL = 0.; vL = 0.; U = 0.; us = 0.; w1 = np.sqrt(2 * np.pi * 1500. * RHO * MU / 2)
    d1, d2, db, e1, e2, eb = y0; ks = 1 - np.exp(-2 * np.pi * 300. * dt); Rs, z2 = 8., .6; am0 = 0.; pp = np.zeros(12); sr1 = np.sqrt(np.pi)
    for t in range(n):
        i = t // sub; w = (t - i * sub) / sub
        for k in range(12): pp[k] = P[i, k] * (1 - w) + P[i + 1, k] * w
        Ps = ps[i] * (1 - w) + ps[i + 1] * w; ab = abd[i] * (1 - w) + abd[i + 1] * w; port = vel[i] * (1 - w) + vel[i + 1] * w
        # vocal folds (vt/folds.py), with the pressure of the first tube above them
        fL, T, zn, m1, m2, mb, k1, k2, kb, kc, x01, x02 = pp; x01 = max(x01, 0.) + ab; x02 = max(x02, 0.) + ab; x1, x2 = x01 + d1, x02 + d2; a1, a2 = 2 * fL * zp * np.log1p(np.exp(min(x1 / zp, 60.))), 2 * fL * zp * np.log1p(np.exp(min(x2 / zp, 60.))); am = min(a1, a2); pg = Ps - Rs * U; pe = p[0]
        if x1 <= 0: P1, P2 = Ps, (pe if x2 > 0 else 0.)
        elif x2 <= 0: P1, P2 = Ps, Ps
        else: P1 = pg - (pg - pe) * (am / a1) ** 2; P2 = pe if a2 >= a1 else pg - (pg - pe) * (am / a2) ** 2
        ph = hold * max(pe, 0.); F1, F2 = (P1 - ph) * fL * zn, (P2 - ph) * fL * (T - zn);          # pressure above the folds also presses on their upper side (assumed share), so they are not blown apart in a closure
        c1, c2, cb = .2 * np.sqrt(m1 * k1), 2 * z2 * np.sqrt(m2 * k2), .2 * np.sqrt(mb * kb); r1, r2 = d1 - db, d2 - db; s1 = -k1 * (r1 + 100. * r1 ** 3) - c1 * (e1 - eb); s2 = -k2 * (r2 + 100. * r2 ** 3) - c2 * (e2 - eb); sb = -kb * (db + 100. * db ** 3) - cb * eb - s1 - s2; g = kc * (d1 - d2)
        if x1 < 0: s1 -= 3 * k1 * (x1 + 500. * x1 ** 3) + .8 * np.sqrt(m1 * k1) * e1
        if x2 < 0: s2 -= 3 * k2 * (x2 + 500. * x2 ** 3) + .8 * np.sqrt(m2 * k2) * e2
        e1 += dt * (s1 - g + F1) / m1; e2 += dt * (s2 + g + F2) / m2; eb += dt * sb / mb; d1 += dt * e1; d2 += dt * e2; db += dt * eb; ag = max(am, 1e-4)
        for k in range(N): a[k] = A[i, k] * (1 - w) + A[i + 1, k] * w; l[k] = L[i, k] * (1 - w) + L[i + 1, k] * w
        # flows
        ind = RHO * (T / ag + l[0] / 2 / a[0]) / dt; g2 = 1.1 * RHO / 2 / ag ** 2; R = Rs + ind + 12 * MU * fL * fL * T / ag ** 3; ng = 0.; re2 = 4 * RHO ** 2 * U * U / MU ** 2 / np.pi / ag
        if re2 > rec * rec: vg = abs(U) / ag; ng = kg * vg ** 3 * ag * n2[t] * (1 - rec * rec / re2)
        dp = Ps - p[0] + ind * U + ng; U = np.sign(dp) * (-R + np.sqrt(R * R + 4 * g2 * abs(dp))) / 2 / g2; u[0] = U
        km = 6
        for k in range(6, N): km = k if a[k] < a[km] else km
        us += ks * (u[km] - us); ac = max(a[km], 1e-4); re2 = 4 * RHO ** 2 * us * us / MU ** 2 / np.pi / ac; vc = abs(us) / ac; nm = kf * vc ** 3 * np.sqrt(ac) * n1[t] * (1 - rec * rec / re2) if re2 > rec * rec and a[km] > close else 0.; kn = min(km + 1, N)
        if km > nv + 5 and teeth[i] > kn: kn = teeth[i]; nm *= bite * n1h[t] / n1[t] if n1[t] != 0. else 0.          # a jet from the tongue tip hits the teeth, a stronger source than the jet alone, and weak at low frequencies
        for k in range(1, N + 1):
            x = a[k - 1]; y = a[k] if k < N else 0.; xm = max(x, .02); ym = max(y, .02); I = RHO * l[k - 1] / 2 / xm; mn = x
            if k < N: I += RHO * l[k] / 2 / ym; mn = min(x, y)
            if mn < close: u[k] = 0.; continue
            r = w1 * lossf * sr1 * l[k - 1] / (xm * np.sqrt(xm)) + 6 * MU * l[k - 1] * wide / x ** 3
            if k < N: r += w1 * lossf * sr1 * l[k] / (ym * np.sqrt(ym)) + 6 * MU * l[k] * wide / y ** 3; r += RHO * abs(u[k]) / 2 * abs(1 / y ** 2 - 1 / x ** 2) if (u[k] > 0) == (y < x) else 0.
            pr = p[k] if k < N else 0.; dp = p[k - 1] - pr + (nm if k == kn else 0.)
            if k == N: z = 128 * RHO * C / 9 / np.pi ** 2 / x; m = 8 * RHO / 3 / np.pi / np.sqrt(np.pi * x); z = z / (1 + dt * z / m); pl = z * (u[N] - uL); uL += dt * pl / m; dp -= pl - z * u[N]; r += z; dp -= 0.          # radiation: resistance beside inertance
            u[k] = (I * u[k] + dt * dp) / (I + dt * r)
        # nose
        for k in range(M + 1):
            I = 0.; r = 0.
            if k > 0: I += RHO * Ln[k - 1] / 2 / An[k - 1]; r += w1 * nloss * sr1 * Ln[k - 1] / An[k - 1] ** 1.5
            if k < M: I += RHO * Ln[k] / 2 / An[k]; r += w1 * nloss * sr1 * Ln[k] / An[k] ** 1.5
            if k == 0:
                if port < .01: v[0] = 0.; continue
                I += RHO * .5 / port; r += 12 * MU * .5 * wide / port ** 3 + RHO * abs(v[0]) / 2 / port ** 2; dp = p[nv] - q[0]
            elif k < M: dp = q[k - 1] - q[k]
            else: x = An[M - 1]; z = 128 * RHO * C / 9 / np.pi ** 2 / x; m = 8 * RHO / 3 / np.pi / np.sqrt(np.pi * x); z = z / (1 + dt * z / m); pl = z * (v[M] - vL); vL += dt * pl / m; dp = q[M - 1] - pl + z * v[M]; r += z
            v[k] = (I * v[k] + dt * dp) / (I + dt * r)
        # pressures and walls
        tot = 0.
        for k in range(N):
            ak = max(a[k], .02); S = 2 * sr1 * np.sqrt(ak) * l[k]; m = wm / S; r = wr / S; st = wk / S; uw[k] = (m * uw[k] + dt * (p[k] - st * xw[k])) / (m + dt * r + dt * dt * st); xw[k] += dt * uw[k]; net = u[k] - u[k + 1] - uw[k] - (D[i, k] * (1 - w) + D[i + 1, k] * w) - (v[0] if k == nv else 0.); p[k] += dt * net * RHO * C * C / (ak * l[k]); tot += uw[k]
        for k in range(M): S = 4 * sr1 * np.sqrt(An[k]) * Ln[k]; m = wm / S; r = wr / S; qw[k] = (m * qw[k] + dt * q[k]) / (m + dt * r); q[k] += dt * (v[k] - v[k + 1] - qw[k]) * RHO * C * C / (An[k] * Ln[k])
        out[t, 0] = u[N]; out[t, 1] = v[M]; out[t, 2] = tot; out[t, 3] = U; out[t, 4] = p[4]; out[t, 5] = ag; out[t, 6] = nm
def synth(A, L, ps, ct, ga, vel, an=None, ta=.2, lc=.6, dt=.005, par=None, seed=0, nose=None, full=False, grow=None):
    """A, L: areas and lengths per control step, glottis to lips. ps lung pressure (cm H2O), ct cricothyroid activation, ga glottal opening set by the arytenoids (cm^2, .045 = shut for voicing), vel area of the velum's port.
    Returns sound pressure at 30 cm, 16 kHz (dyn/cm^2)."""
    s = {**SET, **(par or {})}; an = an or Larynx(); r = int(round(dt / STEP)); T = len(A); tc = np.arange(T) * r; tf = np.arange(T * r + 1); fine = lambda v: np.stack([np.interp(tf, tc, x) for x in np.asarray(v, float).reshape(T, -1).T], 1); A, L = fine(A), np.maximum(fine(L), .27)
    A = ndimage.gaussian_filter1d(np.maximum(A, 0.), 2.0 * .001 / STEP, axis=0, mode='nearest'); ps, ct, ga, vel = (ndimage.gaussian_filter1d(fine(v)[:, 0], 2.0 * .001 / STEP, mode='nearest') for v in (ps, ct, ga, vel)); T, N = A.shape; D = np.zeros((T, N))
    if s['move']: D += s['move'] * np.gradient(ndimage.gaussian_filter1d(A * L, 2., axis=0), STEP, axis=0) * (np.maximum(A, 0) > s['close'])          # cm^3 per s taken up by a part that opens, pushed out by one that closes
    if grow is not None: D[:, 3:NV - 4] += ndimage.gaussian_filter1d(np.interp(tf, tc, grow), 2.)[:, None] / (NV - 7)          # walls of the throat drawn outward, cm^3 per s
    sub = int(round(STEP * SRT)); rng = np.random.default_rng(seed); A[A < s['close']] = 0.; n = (T - 1) * sub; act = [ct, np.broadcast_to(np.asarray(ta, float), (T,)), np.broadcast_to(np.asarray(lc, float), (T,))]
    if s['vary']: act = [a * (1 + s['vary'] * (fluctuation(a, muscle=m, rng=rng) - 1)) for a, m in zip(act, ('CT', 'TA', 'LCA'))]          # firing motor units (vt/motor.py)
    P, _ = posture(*act, an); An, Ln = (NOSE_A, NOSE_L) if nose is None else nose
    b = signal.firwin(255, 7000, fs=SRT); wn = lambda: signal.fftconvolve(rng.normal(size=n + 254), b, 'valid') * np.sqrt(SRT / 2 / 7000); teeth = np.array([N - int(np.searchsorted(np.cumsum(l[::-1]), s['teeth'] + l[-1] + l[-2] - .8)) for l in L]); out = np.zeros((n, 7))
    w1 = wn(); h = np.exp(-2 * np.pi * s['bright'] / SRT); w1h = signal.lfilter([1., -1.], [1., -h], w1) * (1 + h) / 2
    ps = np.asarray(ps, float)
    if s['puff']: g = ndimage.gaussian_filter1d(rng.normal(size=T), 1.2); ps = ps * np.maximum(1 + s['puff'] * g / g.std(), .2)          # uneven pressure under the folds from moment to moment (correlated over about 3 ms), assumed
    _run(P, ps * 980., np.maximum(np.asarray(ga) - .045, -.03) / 2 / an.L0, A, L, D, sub, np.asarray(vel, float), w1, w1h, wn(), teeth, An, Ln, NV, 1. / SRT, s['rec'], s['fric'], s['asp'], s['zip'], s['bite'], s['hold'], s['close'], s['wide'], s['loss'], s['nose_loss'], s['wall_m'], s['wall_r'], s['wall_k'], np.array([.01, .01, 0., 0., 0., 0.]), out)
    y = np.gradient(out[:, 0] + out[:, 1] + s['wall'] * out[:, 2]) * SRT * RHO / 4 / np.pi / 30.; y = signal.resample_poly(y, 1, UP); return (y, out) if full else y
def cycles(ag, thr=.35):
    """F0 per sample from the closing instants of the folds, and where they vibrate."""
    m = signal.sosfiltfilt(signal.butter(2, [50, 400], 'band', fs=SRT / UP, output='sos'), ag[::UP]); k = np.where((m[:-1] >= 0) & (m[1:] < 0))[0]; e = np.sqrt(np.convolve(m ** 2, np.ones(320) / 320, 'same')); k = k[e[k] > thr * np.median(e[e > .1 * e.max()])]; f = FS / np.diff(k); ok = (f > 50) & (f < 350); return (k[:-1] + k[1:])[ok] / 2 / FS, f[ok]
