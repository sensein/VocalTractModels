"""DIVA with target regions and the deformable tongue in closed loop: jaw loads in held vowels, and shifted F1. Closures under load are in palate_pressure.py, because the network
misjudges contact forces.

The command for each sound comes from its region (film/regions.py). Feedback adds to it: a somatosensory part after 40 ms and an auditory part after 100 ms,
each the smallest change of the 16 commands (12 tongue muscles, 4 numbers for jaw and hyoid) that would remove the part of the error that lies outside the region.
Gains are those of control/sim.py. The jaw is a mass of 200 g; its stiffness against a load, 2.1 N per cm, is that of the jaw in vt/muscles.py with little co-contraction.
deformable_loads.py [run] writes results/deformable_loads.json"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); ARG = sys.argv[1:]; sys.argv = sys.argv[:1] + ['none']
from film.regions import *; from control.sim import G0, DA, DS
KJ, MJ = 2.1, .2          # N per cm, kg
WCM = 1 / WU ** 2; WL = (KJ * 100 / MJ) ** .5; DJ = f4(np.linalg.lstsq(np.c_[np.ones(len(U_)), AF.YF[U_, 0], HY[U_]], ((XF - X0) @ JV.T / JS)[U_], rcond=None)[0][1])          # change of the four numbers per cm of jaw opening
def smallest(J, e, w, lam): return (WCM[:, None] * (J * w[:, None]).T) @ jnp.linalg.solve((J * w[:, None] * WCM) @ (J * w[:, None]).T + lam * jnp.eye(len(e)), e * w)
@jax.jit
def loop(V, mid, half, lips, lh, g0, load, shift, voiced, on, reflex):
    """Commands (T, 16), regions over time, lips, larynx; load on the jaw in N (down positive), shift of heard F1 (share), voiced steps; on: gains of the auditory and somatosensory parts, both 0 for no feedback."""
    a0 = V[0, :NA]; z0 = rest(a0, g0); s0 = out_of(V[0], lips[0], lh[0]); W_ = 1 / TOLF
    def f(c, i):
        t, u0, ld = i; a, j, vj, dj, vd, z, vz, bS, fa, fb = c; ts, ta = jnp.maximum(t - DS, 0), jnp.maximum(t - DA, 0)
        dead = lambda s, k: jnp.sign(s - mid[k]) * jax.nn.relu(jnp.abs(s - mid[k]) - half[k]); u = squash(u0 + fa + fb); J = jax.jacfwd(lambda q: out_of(q, lips[t], lh[t]))(u); sA = bS[0].at[0].add(jnp.log1p(shift[ta])); sS = bS[DA - DS]
        eA = -jnp.clip(dead(sA, ta)[:3], -.4, .4) * voiced[ta] * (t >= DA); eS = -dead(sS, ts)[3:] * (t >= DS); eS = eS / jnp.sqrt(1 + (eS * W_[3:] / 6) ** 2); fa = fa * (1 - G0.leak) + on[0] * smallest(J[:3], eA, W_[:3], 1.); fb = fb * (1 - G0.leak) + on[1] * smallest(J[3:], eS, W_[3:], 1.); u = squash(u0 + fa + fb)
        a = a + DT / TA * (u[:NA] - a); vj = (vj + DT * WJ ** 2 * (u[NA:] - j)) / (1 + 2 * DT * WJ); j = j + DT * vj; vd = (vd + DT * (100 * ld / MJ - WL ** 2 * dj)) / (1 + 2 * DT * WL); dj = dj + DT * vd; q = j + dj * DJ
        vz = (vz + DT * W0 ** 2 * (rest(a, q) - z)) / (1 + 2 * DT * W0); z = z + DT * vz; s = jnp.concatenate([senses(surface(z)[:NT], jaw(q), lips[t], lh[t]), touch(a, q)]); return (a, q - dj * DJ, vj, dj, vd, z, vz, jnp.concatenate([bS[1:], s[None]]), fa, fb), dict(s=s, z=z, u=u, jaw=jaw(q), fa=fa, fb=fb)
    T = len(V); c = (a0, g0, jnp.zeros(4), jnp.array(0.), jnp.array(0.), z0, jnp.zeros(14), jnp.tile(s0, (DA + 1, 1)), jnp.zeros(NA + 4), jnp.zeros(NA + 4)); return jax.lax.scan(f, c, (jnp.arange(T), V, load))[1]
def steady(p, M3, known, u0, lips, lh, lam, just_touch=False):
    """Command for one sound held still."""
    i = known.index(p); mid, half = M3[0][i], M3[1][i]
    if just_touch: mid, half = mid.at[9:11].set(.05), half.at[9:11].set(.05)
    return lm(lambda u: residual(u, u0, None, mid, half, jnp.ones(NF_), lips, lh, lam, 1.), u0, 40), mid, half
def lips_of(C, known):
    out = {p: [] for p in known}
    for c, l in C:
        for p, a, b in phones(c['seg'], known): e, h = extras(np.array([a + .6 * (b - a)]), l); out[p].append(np.r_[e[0], h[0]])
    return {p: np.median(v, 0) for p, v in out.items()}
def sequence(ps, durs, M3, known, X_, lam, just_touch=()):
    """Commands, regions, and lips over time for a list of sounds with durations (s)."""
    u = jnp.concatenate([jnp.full(NA, .02), jnp.zeros(4)]); U, M_, H_ = [], [], []
    for n, p in enumerate(ps): u, m_, h_ = steady(p, M3, known, u, f4(X_[p][:2]), X_[p][2], lam, p in just_touch); U.append(u); M_.append(m_); H_.append(h_)
    ed = np.r_[0, np.cumsum(durs)]; T = int(round(ed[-1] / DT)); on = f4(ed[:-1] / DT).at[0].set(-1e3); co = jnp.array([p in CONS for p in ps]); G_ = gates(on, co, T, f4([8., 8., 8., 9.])); i = np.minimum(np.searchsorted(ed[1:], np.arange(T) * DT, side='right'), len(ps) - 1); L_ = f4(np.stack([X_[p] for p in ps])); Lt = G_ @ L_; return G_ @ jnp.stack(U), jnp.stack(M_)[i], jnp.stack(H_)[i], Lt[:, :2], Lt[:, 2], jnp.stack(U)[0, NA:], i, T
if __name__ == '__main__':
    L, C, known, idx = setup(); R = tokens(C, known); M3 = regions(R, known, 1.); X_ = lips_of(C, known); lam = .05; out = {}; NO_, SO = (0., 0.), (0., G0.som); Z0 = lambda T: jnp.zeros(T)
    print('jaw stiffness', KJ, 'N/cm; per cm of jaw', DJ)
    # jaw load in held vowels, and shifted F1
    for p in ('i', 'ɛ', 'æ', 'ɑ', 'ʊ'):
        V, m_, h_, lp, lh, g0, i, T = sequence((p,), (1.3,), M3, known, X_, lam); t0 = 60; ld = jnp.where(jnp.arange(T) >= t0, 1., 0.); base = loop(V, m_, h_, lp, lh, g0, Z0(T), Z0(T), Z0(T), NO_, 0); q = {}; surf = lambda o: np.array(jax.vmap(surface)(o['z']))[:, :NT]
        for nm, g in (('no feedback', NO_), ('feedback', SO)):
            b_ = loop(V, m_, h_, lp, lh, g0, Z0(T), Z0(T), Z0(T) + 1, g, 0); o = loop(V, m_, h_, lp, lh, g0, ld, Z0(T), Z0(T) + 1, g, 0); d = surf(o) - surf(b_); hi = np.array(surf(b_)[0][:, 1]).argmax(); jw = 10 * np.array(o['jaw'] - b_['jaw']); f = 100 * np.expm1(np.array(o['s'] - b_['s'])[:, 0]); q[nm] = {f'{ms} ms': dict(jaw=round(float(jw[t0 + ms // 5]), 2), tongue_top_down=round(float(-10 * d[t0 + ms // 5, hi, 1]), 2), F1_percent=round(float(f[t0 + ms // 5]), 1)) for ms in (40, 100, 200, 600)}
        out[f'jaw load 1 N, /{p}/'] = q; print(p, q, flush=True); q = {}
        for nm, hh, g in (('hearing only, region', h_, (G0.aud, 0.)), ('hearing only, point (2%)', h_.at[:, 0].set(.02).at[:, 1].set(.02), (G0.aud, 0.)), ('hearing and somatosensory, region', h_, (G0.aud, G0.som))):
            b_ = loop(V, m_, hh, lp, lh, g0, Z0(T), Z0(T), Z0(T) + 1, g, 0)
            for sg in (.25, -.2):
                o = loop(V, m_, hh, lp, lh, g0, Z0(T), jnp.where(jnp.arange(T) >= t0, sg, 0.), Z0(T) + 1, g, 0); f = np.array(o['s'] - b_['s'])[:, 0]; resp = -f / np.log1p(sg); q[f'{nm}, {100 * sg:+.0f}%'] = dict(share_900ms=round(float(resp[t0 + 180]), 3), starts_ms=int(5 * np.where(resp[t0:] > .02)[0][0]) if (resp[t0:] > .02).any() else None, F2_percent=round(100 * float(np.expm1(np.array(o['s'] - b_['s'])[t0 + 180, 1])), 1))
        q['F1 above the middle of the region, in half-widths'] = round(float((np.array(b_['s'])[t0, 0] - m_[0, 0]) / h_[0, 0]), 2)
        out[f'shifted F1, /{p}/'] = q; print(p, 'F1 shift', q, 'half-width', np.array(h_[0, :2]).round(3), flush=True)
    json.dump(out, open('results/deformable_loads.json', 'w'), indent=1, ensure_ascii=False)
