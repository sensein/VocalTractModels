# Articulatory control

A model of one talker's speech in two parts: physiology (vocal tract, lungs, vocal folds, airflow) and neural control (feedforward commands, auditory and somatosensory feedback, learning). It is fitted to the 1962 x-ray film of Kenneth Stevens. The question behind it is whether an individual's speech can be described by physiological and control parameters, and whether those parameters predict how that person responds to perturbed feedback.

Everything under Results was run here on December 26, 2026. Values from papers are marked as read. No sound was listened to; sound was judged by measurements and spectrograms.

| Folder | Content |
|---|---|
| `vt/` | Tract geometry, acoustics, airflow, breathing, vocal folds, laryngeal motor units, jaw and tongue muscles, sound synthesis |
| `control/` | DIVA, state feedback, task dynamics, and articulatory target control on the same tract |
| `film/` | Tracing, timing, and fits to the film |
| `people/` | Reduced talker model, fits to perturbation sessions, published data |
| `docs/` | Film, synthesizer, voice, data format, and muscles |

## Results

### Tract and film
| Question | Result |
|---|---|
| Closure voicing against Westbury and Keating (1986) | 71 ms labial and 49 ms velar (read: about 60 ms, and 30% shorter); about 2 ms with rigid walls (read: under 10) |
| Do traced shapes predict the sound? 27 vowels, constants from one half, tested on the other | Traced outline alone: median error F1 5.2%, F2 5.0%, F3 8.1%. Nearest shape the model can make: 4 to 6%, 5%, and 9% |
| Items, DIVA learning, taught posture and sound | rms 0.06 to 0.07 cm for the jaw and lips, 0.09 to 0.18 cm for the tongue and its tip; formants within 4 to 5%, feedforward alone |
| Items, taught sound only | Formants within 4 to 5%; posture off by 0.16 to 0.71 cm, most at the tongue tip |
| Sentences, trial-by-trial DIVA learning | Failed. Several closures were missed and F1 was off by 12 to 22%, because feedback arrives after the segment it concerns has ended |
| Sentences, whole path optimized through the model | All closures made. F1 and F2 within 0.8 to 1.7%, F3 within 5 to 11%; jaw and lips within 0.02 to 0.05 cm, tongue body within 0.12 to 0.21 cm, tongue tip within 0.08 to 0.22 cm |

### Outline of the vocal tract
Shadows of the skull and the jaw are estimated as two layers over the film and subtracted. What is left shows the tongue surface through the teeth, tip included.

- **Tongue.** Traced from the root to the tip in every frame; 89% of the outline has a visible edge. During closures heard in the sound the trace is required to touch the palate.
- **Lips.** A Kalman smoother over the whole film replaces frame-by-frame traces. The outlines meet in every /p/.
- **Velum.** The port opens in all six /n/ tokens of the sentences and hə'nɛ. One opening command per /n/, through a velum with a natural frequency of 30 rad/s, follows the opening to within 0.01 to 0.04 cm2. Opening starts between 0.05 s after and 0.3 s before the tongue closure. The width read when the port must be shut reaches 0.1 cm, so widths from 0.05 to 0.1 cm are called uncertain.
- **Pharynx.** The tongue body and jaw explain most of the tongue root's position (left over: 0.10 to 0.20 cm of 0.46 to 0.59 cm). Adding what is left and lip protrusion improves the predicted F1 a little (4.7 to 4.0%).
- **Larynx.** Followed as a pattern around the arytenoids. It moves over about 1 cm: lowest in /u/, highest in /æ/. Its height hardly varies with F0 within the sentences (r = 0.17 and 0.19). In the average of all frames aligned on the larynx, the space above the vocal folds is visible and puts the glottis 7.3 cm below the reference point. Fits to the formants alone, on two halves of the vowels, gave 7.0 and 7.6 cm.
- **Scale.** 28 pixels per cm assumes a 1 cm calibration grid. The height of the lower jaw at the incisors gives 26.2 (25.0 to 27.4 for one standard deviation of published adult male values), and the distance from C4 to C6 gives 27.7 (25.5 to 30.3). The formants do not settle it. 28 is kept, with an uncertainty of about 7% on all lengths.

### Breathing and voice
- A three-mass vocal fold model turns lung pressure and laryngeal muscle activation into F0, open phase, and level. F0 rises 1.4 to 2.8 Hz per cm H2O, at the low end of what people show, and the source rises 16 dB from 3 to 9 cm H2O.
- F0 and loudness in the film are reproduced by two signals, lung pressure and cricothyroid activation. The synthesized F0 is within about 2% of the film's.
- Cricothyroid activation alone gives most of the F0 variation (median 95% in the items, 96 to 98% in the sentences). Pressure alone gives a third in the items and 17 to 28% in the sentences.
- **Cycle-to-cycle variation.** Two sources were switched on one at a time in the vocal fold model. Irregular firing of motor units (scheme of Manríquez et al., 2019) gives 0.17% jitter and slow drift: neighboring cycles go together (correlation 0.74) and 79% of the variation is below 15 Hz. Airflow noise gives 0.2 to 0.5% jitter that alternates between cycles (correlation -0.5, 6% below 15 Hz). Jitter alone cannot tell the two apart, and the correlation between cycles can. Changes in the tissue and left-right asymmetry are not modeled.
- With pressure held to slow changes, F0 is still matched, but loudness is off by 3.4 dB. The fast pressure changes in the fit therefore probably stand for adjustments of the larynx that the model does not yet separate from breathing.

### Jaw and tongue muscles
Ten muscles can move the jaw and tongue in place of position commands (`docs/muscles.md`).

- They follow the film closely, which ten muscles for five coordinates would be expected to do. No muscle recordings entered the fit, and two of four published patterns come out of it: the posterior genioglossus is most active in high front vowels, and the hyoglossus in low back ones. The styloglossus and anterior genioglossus do not match (published: high back and high front vowels; here: /ɑ/).
- The film fixes the pattern of tongue muscle activity across items (r = 0.92 to 0.99 between solutions) but not its overall level. Stiffness depends on that level, so it needs a load experiment.
- One constant set of activations per phoneme follows the film to within 0.2 to 0.5 mm, and constant position targets do nearly as well (0.3 to 0.5 mm). Planning the path moment by moment is not needed to explain the film.

### Synthetic sound
Mean difference from the recording in 36 mel bands (dB). Settings were chosen on 8 items.

| Synthesizer | 18 other items | Sentences |
|---|---|---|
| First version | 8.1 | 8.1 |
| New source and noise | 7.5 | 7.2 |
| The same with the recorded loudness | 7.1 | 7.2 |
| Vocal fold model, driven by its control signals | 7.6 | 7.5 |

Before the outline was traced again, the three newer versions were 0.5 dB closer on the items (7.0, 6.5, and 7.1) and the same on the sentences.

### From items to sentences
Postures measured in the items, compared with the same phonemes in the sentences: correlations of 0.56 to 0.84 in vowels and 0.54 to 0.71 in consonants. The jaw's range in vowels is about half that of the items. Paths built only from item postures and articulator dynamics correlate 0.3 to 0.8 with the film. Targets learned from isolated items carry over in part, and connected speech needs reduced targets.

### Perturbations
- **Unexpected F1 shift (+25%).** DIVA compensates 23% after 0.9 s, starting at 165 ms. State feedback control reaches 3% at most, starting at 115 ms. Task dynamics and articulatory targets do not respond. The size depends on the gains.
- **Sustained shift.** DIVA stores 38% of the shift in 40 trials and keeps an aftereffect. The state feedback version here has a fixed internal model and stores nothing.
- **Jaw load, 0.3 cm.** Articulatory targets lose the closure. The other schemes keep half or more of it.

### Describing a person
- Near a vowel, the full model reduces to a linear talker with an auditory gain, a somatosensory gain, an auditory delay, and a learning rate. It reproduces the full model's response to within 0.02% of F1.
- Simulated talkers with the trial noise of published data: one session of about 160 trials recovers the auditory gain (r = 0.99), somatosensory gain (0.93), delay (0.97), and learning rate (0.85). Unexpected shifts are best for the first and third, and sustained shifts for the second. If articulator speed also differs between people and is not known, the gains can still be recovered (0.86 or higher). Speed itself is recovered less well (0.67).
- Published single trials (Hantzsch, Parrell, and Niziolek, 2022; 128 sessions, 89 people, 10,304 trials, analyzed here). Compensation is 3.2% of the shift, and the next trial keeps 1.1%. Together these imply a learning rate of 0.10 per trial (0.05 to 0.18 depending on assumptions). SimpleDIVA fits to four sustained F1 shifts gave 0.07 to 0.10 (read: Kearney et al., 2020). The same rate therefore describes both.
- In those data a person's compensation is only moderately repeatable (0.43 between halves of a session, corrected for length), so single sessions of that kind rank people poorly.
- A larger compensation is followed by more adaptation on the next trial, but the correlation is no larger than between pairs of trials that share only slow drift (0.20 against 0.22). These data do not show whether learning follows the feedback command, as in DIVA, or the error itself, as in a state space model.

### Coarticulation in /t/ before seven vowels
At closure onset no visible articulator depended on the vowel (slopes -0.05 to 0.08). At release the tongue body and lips had moved toward it (0.61 and 0.61), and the jaw had not (0.06). A consonant that lets the vowel through predicts held-out tongue paths better than one fixed posture per phoneme (0.165 against 0.197 cm). Letting each articulator leave at its own time does as well (0.171 cm), so the film does not separate these accounts.

## Limits
- One talker, one token per item, 33 ms frames, 20 ms alignment uncertainty, and no perturbations. The film shows what a control model must produce, not how it was learned.
- The glottis is placed from an average of aligned frames, not seen in single frames. Contact between tongue and palate during closures is imposed from the sound. Tracing was checked by eye on about 40 frames by its author, not by a phonetician. The velar opening is in assumed units, because its width is not visible from the side.
- Lung pressure is relative: the recording level is unknown, and the median was set to 7 cm H2O. Whether the recording had automatic level control is not known.
- The vocal fold rules follow Titze and Story (2002) as recalled, not checked against the paper. Tissue constants are from Alzamendi et al. (2022). Tissue stiffness was halved and length raised to 1.8 cm to reach this talker's F0, so those values are not measurements.
- Recovery was tested with the model that generated the data. Real people may differ in ways the model lacks.
- Gains of the state-based schemes and the tactile gain were adjusted after the first runs of the load experiment. `PREDICTIONS.md` was written before and not changed.
- The tongue muscles act on a rigid tongue body, forces and stiffness are assumed, and the controllers do not yet run through the muscles.

## Run
Python 3.12 and `pip install -r requirements.txt`. The film is not in this repository. Film scripts read the folder named by `FILM_DATA` (default `data/film`), which needs `I.npy` (gray frames, 0 to 1) and `a.wav` (sound, mono), both made from the film with ffmpeg. The film and its annotations are the Hugging Face dataset `satrajit/ken-stevens-xray-film`, currently private; everything else in that folder is written by the scripts.

1. Tracing: `film/track_rigid.py`, `film/track_soft.py`, `film/track_body.py`, `film/track_velum.py`, `film/track_lower_lip.py`, `film/layers.py`, `film/track_airway.py`, `film/track_tongue.py`, `film/track_lip_outline.py`; `film/outline.py` joins them, `film/overlay.py OUT.mp4` draws them on the film, and `film/export_dataset.py FOLDER` writes the annotation files
2. Timing and checks: `film/events.py`, `film/sync.py`, `film/formants_from_film.py`, `film/traced_shapes.py`, `film/scale_check.py`, `film/formant_check.py`, `film/pharynx_lips.py`, `film/velum_fit.py`, `film/coarticulation.py`
3. Model without the film: `control/forward.py`, `experiments/validate.py`, `experiments/perturb.py E12|E34`, `experiments/aero_exp.py`, `experiments/voice_variation.py`, `pytest tests`
4. Fits: `film/fit_controller.py film|audio`, `film/fit_sentences.py`, `film/optimize.py 0|1 film`, `film/optimize_items.py 0|1|2 3`
5. Voice and sound: `film/voice_fit.py`, `film/tune_sound.py`, `film/eval_sound.py 0 1`, `film/transfer.py`, `film/render.py OUT.mp4`, `film/figure2.py OUT.png`
6. Muscles: `film/muscle_fit.py fit|redundancy|steps`, `film/figure_muscles.py OUT.png`
7. Talkers: `people/check.py`, `people/recover.py`, `people/public_data.py` (needs `data/public/byTrial_4_23_21.csv` from [blab-lab/postMan](https://github.com/blab-lab/postMan)), `people/session.py FOLDER`
