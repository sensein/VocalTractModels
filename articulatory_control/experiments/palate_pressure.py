"""Closures under a lowered jaw, solved with the finite element mesh itself (not its network): commands from the target regions, with the pressure on the
palate that they ask for, against commands that only just touch. The jaw goes down in steps of 1 mm while the commands stay the same.
Writes results/palate_pressure.json"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); sys.argv = sys.argv[:1] + ['none']
from film.regions import *; from film.tongue_net import solve_from, starts, roof, pressure, jaw_step, XSPLIT
m = m_; top = np.array(m.top); K, X, A = starts(); DN = jaw_step(); f = solve_from(m, palate=roof); F0 = [fixed(m, int(k)) for k in K]
def nodes_of(j): x = X0 + (np.array(j) * JS) @ JV; b = fixed(m, int(K[0])).copy(); b[[0, 1]] = x[:4].reshape(2, 2); b[3] = x[4:]; ref = fixed(m, int(K[np.argmin([np.abs(q[[0, 1, 3]] - b[[0, 1, 3]]).sum() for q in F0])])); b[2] = b[0] + ref[2] - ref[0]; b[4] = b[3] + ref[4] - ref[3]; return b
def settle(a, xf):
    """Resting mesh for activations a and fixed nodes xf, from the nearest solved shape of the film."""
    i = int(np.argmin([((A[q] - a) ** 2).sum() * 20 + ((F0[q] - xf) ** 2).sum() for q in range(len(K))])); x, g = f(jnp.array(X[i])[None], jnp.array(A[i])[None], jnp.array(a)[None], jnp.array(F0[i])[None], jnp.array(xf)[None]); return np.array(x[0]), float(g[0])
def look(x, front): P = f4(x[top]); q, _, _ = nearest(P, ROOF); u = P[:, 1] - jnp.interp(P[:, 0], ROOF[:, 0], ROOF[:, 1]); d = np.array(jnp.sqrt(((q - P) ** 2).sum(1))) * (np.array(u) < 0); s = np.array(P[:, 0]) > XSPLIT; F = np.array(pressure(P)); return round(10 * float(d[s if front else ~s].min()), 2), round(float(F[0 if front else 1]), 2)
if __name__ == '__main__':
    L, C, known, idx = setup(); R = tokens(C, known); mid, half, _ = regions(R, known, 1.); out = {}
    from experiments.deformable_loads import lips_of
    XL = lips_of(C, known)
    for v, c in (('ɑ', 't'), ('ɛ', 't'), ('ɑ', 'd'), ('ɛ', 'n'), ('ɑ', 'k'), ('ɛ', 'k'), ('i', 'g')):
        front = c not in BODY; u = jnp.concatenate([jnp.full(NA, .02), jnp.zeros(4)]); u = lm(lambda q: residual(q, u, None, mid[idx[v]], half[idx[v]], jnp.ones(NF_), f4(XL[v][:2]), XL[v][2], .05, 1.), u, 40)
        for nm, lo, hi in (('pressure', *map(float, TOUCH)), ('just touching', 0., .1)):
            i = idx[c]; col = 9 if front else 10; m_i, h_i = mid[i].at[col].set((lo + hi) / 2), half[i].at[col].set((hi - lo) / 2); a0 = np.array(u[:NA]); w = lm(lambda q: residual(q, u, None, m_i, h_i, jnp.ones(NF_), f4(XL[c][:2]), XL[c][2], .05, 1.), u, 40); xf = nodes_of(w[NA:]); a = np.array(w[:NA]); r = []
            goal = 1. if nm == 'pressure' else 0.
            if nm == 'pressure':          # the network misjudges the force by up to 1 kPa cm, so the command is made stronger until the mesh itself presses with 1 kPa cm
                for s_ in (1., 1.25, 1.5, 2., 2.5, 3., 4.):
                    b = np.clip(a0 + s_ * (a - a0), 0, 1); x, g = settle(b, xf); s__ = s_
                    if look(x, front)[1] >= goal: break
                a = b
            for d in (0, 1, 2, 3, 4, 5, 6): x, g = settle(a, xf + d * .1 * DN); r.append((d, *look(x, front), round(g, 4)))
            out[f'{v}{c}, {nm}'] = dict(steps=r, highest=round(float(a.max()), 2), command={SH_: int(round(100 * q)) for SH_, q in zip(TS, a) if q > .03}, network_force=round(float(np.expm1(max(float(touch(w[:NA], w[NA:])[0 if front else 1]), 0))), 2)); print(f'{v}{c}', nm, r, out[f'{v}{c}, {nm}']['command'], out[f'{v}{c}, {nm}']['network_force'], flush=True)
    json.dump(out, open('results/palate_pressure.json', 'w'), indent=1, ensure_ascii=False)
