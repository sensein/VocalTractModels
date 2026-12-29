"""Curves traced through a film. The position along each row (or ray) is chosen by dynamic programming over the rows, then passes over
the film pull each frame toward a running median of its neighbors. Input is evidence of shape (frames, rows, positions)."""
import numpy as np; from scipy.ndimage import median_filter, uniform_filter1d
def dp(E, prior=None, lam=0., pen=.045, cap=1.2):
    n, r = E.shape; j = np.arange(r); T = np.minimum(pen * (j[:, None] - j[None]) ** 2, cap); C = -E
    if prior is not None: C = C + lam * np.minimum((j[None] - prior[:, None]) ** 2, 60)
    D = C[0]; B = np.zeros((n, r), int)
    for a in range(1, n): q = D[None] + T; B[a] = q.argmin(1); D = C[a] + q[j, B[a]]
    p = np.zeros(n, int); p[-1] = D.argmin()
    for a in range(n - 1, 0, -1): p[a - 1] = B[a, p[a]]
    return p
def trace(E, lams=(.004, .01, .02), pen=.045, cap=1.2, width=5):
    p = np.stack([dp(e, pen=pen, cap=cap) for e in E]).astype(float)
    for lam in lams: q = uniform_filter1d(median_filter(p, (width, 1)), 3, axis=0); p = np.stack([dp(e, o, lam, pen, cap) for e, o in zip(E, q)]).astype(float)
    return p, np.take_along_axis(E, p.astype(int)[..., None], 2)[..., 0]
def viterbi(S, C, pen, cap=9.):
    """One moving point: S (frames, candidates) evidence, C (candidates, 2) positions."""
    D2 = np.minimum(pen * ((C[:, None] - C[None]) ** 2).sum(-1), cap); V = S[0].copy(); B = np.zeros(S.shape, int); r = np.arange(len(C))
    for t in range(1, len(S)): q = V[None] - D2; B[t] = q.argmax(1); V = S[t] + q[r, B[t]]
    p = np.zeros(len(S), int); p[-1] = V.argmax()
    for t in range(len(S) - 1, 0, -1): p[t - 1] = B[t, p[t]]
    return p
def kalman(Y, R, mu, B, q, passes=4, nu=4.):
    """Kalman filter and Rauch-Tung-Striebel smoother for a contour Y (frames, points) that changes in a few shape modes B (points, modes),
    each with a position and a velocity. R is the variance of each measurement. Points that disagree with the smoothed contour get less
    weight on the next pass (Student t), so a jump to another edge does not pull the outline. Returns contour, its sd, weights, log likelihood."""
    N, m = len(Y), B.shape[1]; s2 = ((Y - mu) @ B).var(0) + 1e-6; F = np.eye(2 * m); F[:m, m:] = np.eye(m); Q = np.zeros((2 * m, 2 * m)); Q[:m, :m] = np.diag(q * s2 / 3); Q[:m, m:] = Q[m:, :m] = np.diag(q * s2 / 2); Q[m:, m:] = np.diag(q * s2); H = np.c_[B, np.zeros_like(B)]; w = np.ones_like(Y)
    for _ in range(passes):
        x, P = np.zeros(2 * m), np.diag(np.r_[s2 * 4, s2]); xs, Ps, xp, Pp, ll = np.zeros((N, 2 * m)), np.zeros((N, 2 * m, 2 * m)), np.zeros((N, 2 * m)), np.zeros((N, 2 * m, 2 * m)), 0.
        for t in range(N):
            if t: x, P = F @ x, F @ P @ F.T + Q
            xp[t], Pp[t] = x, P; r = R[t] / w[t]; iv = (H / r[:, None]).T; e = Y[t] - mu - H @ x; Pn = np.linalg.inv(np.linalg.inv(P) + iv @ H); g = iv @ e; ll += -.5 * ((e ** 2 / r).sum() - g @ Pn @ g + np.log(r).sum() + np.linalg.slogdet(P)[1] - np.linalg.slogdet(Pn)[1]); x, P = x + Pn @ g, Pn; xs[t], Ps[t] = x, P
        for t in range(N - 2, -1, -1): K = Ps[t] @ F.T @ np.linalg.inv(Pp[t + 1]); xs[t] += K @ (xs[t + 1] - xp[t + 1]); Ps[t] += K @ (Ps[t + 1] - Pp[t + 1]) @ K.T
        Z = mu + xs[:, :m] @ B.T; sd = np.sqrt(np.einsum('pi,tij,pj->tp', B, Ps[:, :m, :m], B)); w = (nu + 1) / (nu + ((Y - Z) ** 2 + sd ** 2) / R)
    return Z, sd, w, ll
