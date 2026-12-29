"""Write the dataset's annotation files: tracks.csv (one row per film frame) and outline.csv.gz (the whole outline in film pixels). export_dataset.py FOLDER"""
import sys, pathlib, gzip, csv; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, film.outline as OL; from film.track_lip_outline import opening; from film.overlay import raw, OPEN, S0, FPS, jaw
NAME = {'Glottis, white (from average)': 'glottis', 'Tongue surface': 'tongue', 'Hard palate': 'hard_palate', 'Velum': 'velum', 'Rear pharyngeal wall': 'rear_pharyngeal_wall', 'Epiglottis': 'epiglottis', 'Larynx': 'larynx', 'Lips and chin': 'lips_and_chin', 'Jaw': 'jaw'}
if __name__ == '__main__':
    out = pathlib.Path(sys.argv[1]); F = np.load(f'{DATA}/features.npz'); g, lo, up = opening(OL.Q['Z'], OL.Q['L']); O = np.array([223., 115.]); N = len(g); sd = OL.Q['sd']
    with open(out / 'tracks.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow('frame,time_s,jaw_opening_cm,lip_gap_cm,upper_lip_front_cm,lower_lip_front_cm,tongue_body_x_cm,tongue_body_y_cm,tongue_tip_x_cm,tongue_tip_y_cm,larynx_height_cm,hyoid_height_cm,mental_spine_x_cm,mental_spine_y_cm,velum_port_cm,velum_port,closure_from_sound'.split(','))
        for k in range(N):
            P = (OL.TP[k] - O) * [1, -1] / 28; e = P[OL.NT[k] - 1]; c = int(OL.T['closure'][k]); w.writerow([k + S0, f'{(k + S0) / FPS:.3f}'] + [f'{v:.3f}' for v in (F['jaw'][k], g[k], up[k], lo[k], *F['tb'][k], *e, F['larynx'][k], F['hy'][k], *((OL.SPINE[k] - O) * [1, -1] / 28), OPEN[k])] + ['open' if OPEN[k] >= .1 else 'uncertain' if OPEN[k] >= .03 else 'shut', ['', 'back', 'front', 'both'][c]])
    n = 0; SE = {('velum', 1): .7, ('rear_pharyngeal_wall', 1): .75, ('epiglottis', 1): 1.5, ('epiglottis', 0): 1.5, ('velum', 0): 2.1}          # mm: 68% of marked points lie closer than this, by structure and visibility
    lip = [np.vstack([OL.LIPS[j][k] for j in range(3)]) for k in range(N)]
    with gzip.open(out / 'outline.csv.gz', 'wt', newline='') as f:
        w = csv.writer(f); w.writerow('frame,structure,part,point,x_px,y_px,seen,se_mm'.split(','))
        for k in range(N):
            cnt = {}; tp = np.vstack([OL.TP[k][:OL.NT[k]], OL.UNDER[k][1:]]); ts = np.r_[OL.TSE[k][:OL.NT[k]], OL.UNDER_SE[k][1:]] / 2.8
            for nm, P, seen in OL.parts(k) + [('Jaw', jaw(k), False)]:
                a = NAME[nm]; cnt[a] = cnt.get(a, 0) + 1; st = 3 if a == 'rear_pharyngeal_wall' else 2 if a in ('velum', 'lips_and_chin') and len(P) > 12 else 1; Q = raw(P, k); s = np.broadcast_to(np.asarray(seen, bool), (len(P),)) if np.ndim(seen) else np.full(len(P), bool(seen))
                for i, j in enumerate(range(0, len(P), st)): w.writerow([k + S0, a, cnt[a], i + 1, f'{Q[j, 0]:.1f}', f'{Q[j, 1]:.1f}', int(s[j]), f"{OL.Q['se'][k][np.hypot(*(lip[k] - P[j]).T).argmin()] / 2.8:.2f}" if a == 'lips_and_chin' else f'{ts[np.hypot(*(tp - P[j]).T).argmin()]:.2f}' if a == 'tongue' and cnt[a] == 1 else 3.0 if a == 'tongue' else SE.get((a, int(s[j])), '')]); n += 1
    print(n, 'outline points')
