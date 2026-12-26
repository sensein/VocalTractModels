# Articulatory control of the Ken Stevens x-ray film

A DIVA-type controller with separate feedforward, auditory, and somatosensory pathways drives a physics-based vocal tract fitted to the film speaker. Three other control schemes run on the same plant. See `docs/` for the film, the synthesizer, and the muscle plan, and `PREDICTIONS.md` for predictions written before the experiments.

## Results (all run here, December 26, 2026)

| Question | Result |
|---|---|
| Aerodynamics against Westbury and Keating (1986) | Closure voicing 71 ms labial and 49 ms velar (theirs: about 60 ms, and 30% shorter); about 2 ms with rigid walls (theirs: under 10) |
| Do traced shapes predict the sound? 27 vowels, constants from one half, tested on the other | Median error F1 2.5 and 3.7%, F2 7.1 and 10.9%, F3 6.3 and 9.3% |
| Synthetic targets with known answers, 15 items, learned from schwa | Formants within 2.7, 2.0, and 3.8% (F1-F3, median); all closures made; criterion reached in a median of 3 attempts; feedforward alone performs the same |
| Is the talker's articulation recovered from sound? | No. Posture errors are 0.2 to 0.7 of each articulator's typical range |
| Film, 26 items, taught posture and sound | rms 0.05 to 0.11 cm per articulator, formants within about 5%, feedforward alone |
| Film, taught sound and place of closure only | Same formant error (about 5%), posture off by 0.1 to 0.4 cm, near the film's own variation |

### Theories
- **Coarticulation in /t/ before seven vowels.** At closure onset no visible articulator depended on the vowel (slopes -0.12 to 0.17). During the closure the tongue body and lips moved toward it (slopes 0.48 and 0.43 at release) while the jaw stayed (0.10; spread 0.06 cm against 0.26 cm in the vowels). One posture per phoneme, released all at once, predicts held-out tongue-body paths worse than a consonant that lets the vowel through (0.151 against 0.106 cm). Letting each articulator leave the consonant at its own time does as well (0.116 cm; interval of the difference includes zero), so the film does not separate these two accounts. The stated gestural prediction, vowel-dependent tongue body already at closure, was not borne out at closure onset.
- **Unexpected F1 shift (+25%).** DIVA 24% compensation from 155 ms; state feedback 5% from 115 ms; none in the other two. Published onset: about 136 ms (Tourville et al., 2008). Size depends on gains, so it does not decide between them.
- **Sustained shift.** DIVA adapts (39% in 40 trials at a learning rate of 0.1) and keeps an aftereffect. The state feedback version here has a fixed internal model and shows none; a version that adapts its model was not built.
- **Jaw load, 0.3 cm.** Servoing each articulator loses the closure. The other three keep most of it (70 to 80 of 90 ms for /p/, 40 to 65 of about 75 ms for /t/), with an upper lip response for /p/ and none for /t/. The response begins near 85 ms in the state-based schemes and 195 ms in DIVA with the gains used. With a 0.6 cm load every scheme loses all or most of the closure within its 130 ms.
- **Voice onset.** With one glottal gesture for all places, the plant gives /t/ 100, /k/ 90, and /p/ 80 ms; the film gives 76 (n = 9), 58 (n = 2), and 56 (n = 3) ms. The prediction that velars exceed labials holds only weakly in the film.

### Limits
- Gains of the state-based schemes, the closure target, and the tactile gain were adjusted after first runs of the load experiment; the predictions were not changed. Latencies and sizes depend on these gains. The pattern across tasks does not.
- The film has one speaker, one token per item, no perturbation, 33 ms frames, and 20 ms alignment uncertainty. It cannot separate DIVA from state feedback, nor show what was learned or how.
- The tongue tip and glottis in the film fits are inferred from the sound, not seen. Closure timing and the glottal gesture are set from the sound track, not learned.
- The alpha values in the coarticulation model were chosen on the same held-out error they are compared on, which favors that model slightly.
- Wall stiffness was set to reproduce the labial voicing duration within the range of published tissue values as recalled; the velar and rigid-wall results are then predictions.
- Five items with an initial /i/ (or /hi/) and the two sentences are tracked but not fitted.

## Run
Python 3.12 and `pip install -r requirements.txt`. The film is not in this repository. Film scripts read the folder named by `FILM_DATA` (default `data/film`), which needs `I.npy` (gray frames) and `a.wav` (sound), both made from the film with ffmpeg; everything else in that folder is written by the scripts.

1. Tracing: `film/track_rigid.py`, `film/track_soft.py`, `film/track_body.py`, `film/track_velum.py`, `film/track_lips.py`
2. Timing and checks: `film/events.py`, `film/sync.py`, `film/formants_from_film.py`, `film/pharynx_lips.py`, `film/velum_fit.py`, `film/coarticulation.py`
3. Model without the film: `control/forward.py`, `experiments/validate.py`, `experiments/perturb.py E12|E34`, `experiments/aero_exp.py`, `pytest tests`
4. Fits: `film/fit_controller.py film|audio`, `film/fit_sentences.py`, `film/optimize.py 0|1 film`, `film/optimize_items.py 0|1|2 3`
5. Voice and sound: `film/voice_fit.py`, `film/tune_sound.py`, `film/eval_sound.py 0 1`, `film/render.py`
