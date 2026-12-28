"""Movement goals learned from natural speech: SPARC's twelve channels over time, reached through a linear map from the model's points. The shapes of the sounds stay Ken's; the goal says when the movements start, how large they are, and how they overlap."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from control.speak import *; import control.speak as CS
MAPF = str(pathlib.Path(__file__).parent / 'sparc_map.npz')
def learn_map(X, Y, W, l=3.):
    """X, Y, W: lists of points and channels at 50 per s and where there is sound. Saves the map."""
    A = np.concatenate([x[w] for x, w in zip(X, W)]); B = np.concatenate([y[w] for y, w in zip(Y, W)]); m, s = A.mean(0), A.std(0) + 1e-3; Z = np.c_[(A - m) / s, np.ones(len(A))]; R = np.eye(Z.shape[1]) * l; R[-1, -1] = 0; M = np.linalg.solve(Z.T @ Z + R, Z.T @ B); C = np.cov(((A - m) / s).T); e, V = np.linalg.eigh(C + .02 * np.eye(len(C))); np.savez(MAPF, m=m, s=s, M=M, Q=V / np.sqrt(e))
def channels(z, j, l, K=[None], far=False):
    """SPARC's channels for one moment of the model. far: also how far the posture is from those the map was learned on (1 = usual)."""
    if K[0] is None: q = np.load(MAPF); K[0] = {k: np.array(q[k], 'f4') for k in q}
    P = surface(z)[2:NT].reshape(-1); x = (jnp.concatenate([P, j, l]) - K[0]['m']) / K[0]['s']; c = jnp.concatenate([x, jnp.ones(1)]) @ K[0]['M']; return (c, ((x @ K[0]['Q']) ** 2).mean()) if far else c
def follow(goal, t0, w=1., weight=1.5, near=1.):
    """Sets the goal: channels at 50 per s from time t0 on, each taken around its own mean, w = where it counts. Returns nothing; call off() when done."""
    n = len(goal); i = np.round((t0 + (np.arange(n) + .5) * .02) / DT).astype(int); w = np.ones(n) * w; w = f4(w / w.sum()); goal = np.asarray(goal, float); goal = f4(goal - (goal * np.array(w)[:, None]).sum(0))
    def f(z, j, L): c, d = jax.vmap(lambda a, b, l: channels(a, b, l, far=True))(z[i], j[i], L[i]); c = c - (c * w[:, None]).sum(0); return weight * ((jnp.sqrt(1 + ((c - goal) / .5) ** 2) - 1).sum(1) * w).sum() + near * (jax.nn.softplus((d - 1.5) * 4) / 4 * w).sum()
    CS.EXTRA[0] = f
def off(): CS.EXTRA[0] = None
def heard(H, i, lh, ve, ga, ps):
    """What the model expects to hear from itself (listen/hear_itself.py), as a function of the state at the moments i."""
    from listen.hear_itself import run
    lh, ve, ga, ps = (f4(np.asarray(x)[i]) for x in (lh, ve, ga, ps))
    def g(z, j, L):
        def one(z, j, l, h): P = surface(z)[:NT]; (A, Ls), _ = tract(P, jaw(j), h, l); return jnp.concatenate([P[2:].reshape(-1), j, l, jnp.log(jnp.maximum(A, .01)), Ls.sum()[None], h[None]])
        x = jax.vmap(one)(z[i], j[i], L[i], lh); return run(H, jnp.concatenate([x, ve[:, None], jnp.log(jnp.maximum(ga, .005))[:, None], ps[:, None] / 8], 1))
    return g
def follow_heard(H, goal, t0, lh, ve, ga, ps, weight=1.5):
    """As follow(), but through what the model expects to hear from its whole state rather than through its points alone."""
    i = np.round((t0 + (np.arange(len(goal)) + .5) * .02) / DT).astype(int); goal = np.asarray(goal, float); goal = f4(goal - goal.mean(0)); g = heard(H, i, lh, ve, ga, ps)
    def f(z, j, L): c = g(z, j, L); c = c - c.mean(0); return weight * (jnp.sqrt(1 + ((c - goal) / .5) ** 2) - 1).sum(1).mean()
    CS.EXTRA[0] = f; return g
