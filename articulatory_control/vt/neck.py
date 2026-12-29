"""Muscles of the soft palate, the hyoid bone, the larynx, and the pharyngeal wall.

Five coordinates (cm): closing of the soft palate from its open position at rest, hyoid front-back and height, larynx height, and the rear wall of the pharynx
(forward). Each is a mass on a passive spring; the larynx also hangs from the hyoid by a membrane. Eleven muscles pull on them. Directions follow anatomy.
Force, stiffness, and mass are set to plausible orders of size, not measured, so only patterns and ratios of the activations have a meaning.
With eleven muscles on five coordinates a movement never fixes the activations: `ranges` gives what remains open."""
import numpy as np, jax, jax.numpy as jnp
COORD = ['Soft palate', 'Hyoid front-back', 'Hyoid height', 'Larynx height', 'Pharyngeal wall']
MUS = ['Levator veli palatini', 'Palatoglossus', 'Palatopharyngeus', 'Superior constrictor', 'Middle constrictor', 'Geniohyoid', 'Anterior digastric', 'Stylohyoid and posterior digastric', 'Sternohyoid and omohyoid', 'Thyrohyoid', 'Sternothyroid']
SH = ['LVP', 'PG', 'PPH', 'SPC', 'MPC', 'GH', 'ABD', 'SH', 'STH', 'TH', 'STT']; NM, NQ = 11, 5
#                 VE    HX    HY    LY   PW
DIR = np.array([[1., 0., 0., 0., 0.], [-1., 0., 0., 0., 0.], [-.5, 0., 0., .6, .3], [0., 0., 0., 0., 1.], [0., -.7, .2, 0., .5], [0., .95, .3, 0., 0.], [0., .6, .7, 0., 0.], [0., -.6, .8, 0., 0.], [0., -.1, -1., 0., 0.], [0., 0., -.5, .9, 0.], [0., 0., 0., -1., 0.]])
FM = np.array([.5, .3, .5, .6, 1., 2., 1.5, 1.5, 2.5, 1.5, 1.5])          # largest force, N
K = np.array([.3, .6, .6, .6, .8]); M = np.array([5., 25., 25., 40., 15.]); B = 2 * .9 * np.sqrt(K * 1e5 * M) / 1e5; KL = .5; TAU = .015          # N per cm, g, N s per cm, membrane from hyoid to larynx N per cm, activation time s
KM = np.diag(K); KM[2, 2] += KL; KM[3, 3] += KL; KM[2, 3] -= KL; KM[3, 2] -= KL; A = (DIR * FM[:, None]).T
def need(x, v, acc): """Net muscle force (N) for a movement: positions from rest, speeds, accelerations (n, 5)."""; return x @ KM + v * B + acc * M / 1e5
def least(f, lam=1e-3):
    """Smallest activations (sum of squares) between 0 and 1 that give the net force f."""
    from scipy.optimize import lsq_linear; w = 30.; return np.stack([lsq_linear(np.vstack([w * A, np.eye(NM) * lam ** .5 * 5]), np.r_[w * g, np.zeros(NM)], (0, 1)).x for g in np.atleast_2d(f)])
def ranges(f, tol=.02):
    """Lowest and highest activation of each muscle that still give the net force f within tol (N)."""
    from scipy.optimize import linprog; G = np.vstack([A, -A]); h = np.r_[f + tol, tol - f]; out = np.full((NM, 2), np.nan)
    for i in range(NM):
        for j, s in enumerate((1., -1.)):
            r = linprog(s * np.eye(NM)[i], A_ub=G, b_ub=h, bounds=(0, 1)); out[i, j] = r.x[i] if r.status == 0 else np.nan
    return out
def step(s, a_cmd, load=0., dt=.005, sub=5):
    x, v, a = s; h = dt / sub
    def f(c, _): x, v, a = c; a = a + h / TAU * (a_cmd - a); F = jnp.array(A) @ a - jnp.array(KM) @ x + load; v = (v + h * F * 1e5 / M) / (1 + h * B * 1e5 / M); return (x + h * v, v, a), None
    return jax.lax.scan(f, (x, v, a), None, length=sub)[0]
