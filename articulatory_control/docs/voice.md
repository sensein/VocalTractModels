# Breathing and voice

## Breathing (`vt/respiration.py`)
Alveolar pressure is the elastic recoil of the lungs and chest wall at the current volume, plus the pressure of the expiratory muscles, minus that of the inspiratory muscles. Both muscle groups respond with a 60 ms time constant. Air flow through the glottis lowers the volume, so recoil changes during an utterance and the commands must change with it. `feedforward` computes the commands that hold a target pressure. For each sentence the model uses about 0.7 L, and the net muscle pressure runs from about -6 to +6 cm H2O when the sentence starts at 2.9 L above residual volume. That starting volume is assumed.

## Vocal folds (`vt/folds.py`)
Three masses per side (body, lower cover, upper cover; Story and Titze, 1995). Cricothyroid, thyroarytenoid, and lateral cricoarytenoid activations set length, thickness, layer depths, tissue stress, masses, and stiffnesses. The air column above the folds adds inertance, which skews the flow pulse and lets the folds vibrate at normal pressures. The glottal opening gestures of the tract model spread the folds, so voicing starts and stops by itself.

LaDIVA (Weerathunge et al., 2022, PLoS Computational Biology, 18:e1010159; abstract read) joined DIVA to a body-cover model earlier and tested it on F0 perturbations. The addition here is breathing, supraglottal airflow, and a fit to one talker's recordings.

## Cycle-to-cycle variation (`vt/motor.py`)
Jitter and shimmer have several sources: irregular firing of motor units, airflow noise, tissue properties, incomplete closure, and asymmetry between the folds. The first two are modeled. Motor units follow the scheme of Manríquez et al. (2019, doi 10.1109/TNSRE.2019.2906030); units per group, twitch times, recruitment, and irregularity are theirs, while the twitch shape and normalization are ours because the equations were not readable in the copy used. They report jitter below 0.2% from this source, and the model here gives 0.17%. The size of the airflow noise (2 or 5% of lung pressure) is assumed.

## Fit (`film/voice_fit.py`)
Each voiced frame gives two numbers: F0, and the level of the source once the fitted tract's own effect on level is removed. A table of the fold model maps lung pressure and cricothyroid activation to the same two numbers. The inverse, smoothed over 30 ms knots, gives both signals. Thyroarytenoid (0.2) and lateral cricoarytenoid (0.6) activation are held fixed, so any change they made appears in the other two.

## Next
- Let adduction vary, using the open phase or spectral tilt as a third measurement, so that loudness from the larynx and from the lungs can be told apart.
- Close the loop for F0: auditory and somatosensory feedback on cricothyroid activation and lung pressure, tested on pitch-shift data.
