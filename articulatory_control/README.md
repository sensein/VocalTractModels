# Articulatory control

A model of one talker's speech in two parts: physiology (vocal tract, lungs, vocal folds, airflow) and neural control (feedforward commands, auditory and somatosensory feedback, learning). It is fitted to the 1962 x-ray film of Kenneth Stevens. The question behind it is whether an individual's speech can be described by physiological and control parameters, and whether those parameters predict how that person responds to perturbed feedback.

Everything under Results was run here on December 26, 2026. Values from papers are marked as read. No sound was listened to; sound was judged by measurements and spectrograms.

| Folder | Content |
|---|---|
| `vt/` | Tract geometry, acoustics, airflow, breathing, vocal folds, laryngeal motor units, jaw, tongue, and facial muscles, sound synthesis |
| `control/` | DIVA, state feedback, task dynamics, and articulatory target control on the same tract, with position or muscle commands |
| `film/` | Tracing, timing, and fits to the film |
| `people/` | Reduced talker model, fits to perturbation sessions, published data |
| `docs/` | Film, synthesizer, voice, data format, and muscles |

## Results

### Tract and film
| Question | Result |
|---|---|
| Closure voicing against Westbury and Keating (1986) | 71 ms labial and 49 ms velar (read: about 60 ms, and 30% shorter); about 2 ms with rigid walls (read: under 10) |
| Do traced shapes predict the sound? 27 vowels, constants from one half, tested on the other | Traced outline alone: median error F1 4.1%, F2 3.1%, F3 7.5% (before the tongue root and the lips were traced again: 4.6, 5.2, and 6.6%). Nearest shape the model can make: about 4%, 4 to 5%, and 8 to 9% |
| Items, DIVA learning, taught posture and sound | rms 0.05 to 0.07 cm for the jaw and the height of the lips, 0.10 cm for lip protrusion, 0.10 to 0.17 cm for the tongue and its tip; formants within 4 to 6%, feedforward alone |
| Items, taught sound only | Formants within 4 to 5%; posture off by 0.12 to 0.64 cm, most at the tongue tip |
| Sentences, trial-by-trial DIVA learning | Failed. Several closures were missed and F1 was off by 12 to 22%, because feedback arrives after the segment it concerns has ended |
| Sentences, whole path optimized through the model | All closures made. F1 and F2 within 1.4 to 2.0%, F3 within 7 to 12%; jaw and lips within 0.03 to 0.12 cm, tongue body within 0.14 to 0.22 cm, tongue tip within 0.07 to 0.27 cm. Lip protrusion is now held to the film as well |

### Outline of the vocal tract
Each frame is first combined with its neighbors along their optical flow, with poor frames given less weight. Shadows of the skull and the jaw are estimated as two layers over the film and subtracted. What is left shows the tongue surface through the teeth, tip included. On 12 frames that an AI system marked beforehand, the outline lies 0.5 to 0.8 mm from the marks at the median, for every structure marked (`docs/film.md`).

- **Tongue.** Traced from the vallecula to the tip in every frame; 87% of the outline has a visible edge. Below the jaw the earlier trace was 2.3 mm off at the median and over 9 mm in one tenth of the points: it stopped too high in high front vowels, /u/, /k/, and /g/, and followed the epiglottis in low back vowels. The new one is within 0.8 mm (30 frames marked by an AI system). The epiglottis has its own trace. During closures heard in the sound the trace is required to touch the palate.
- **Lips.** Traced a second time with thresholds set by local contrast, continuity between frames, and an uncertainty for each point. The first trace cut off the thin, dim front of the upper lip, which lies in the glare at the edge of the x-ray beam: 1.1 mm too short at the median and 3 to 5 mm in rounded sounds. On frames kept out of the tuning the front of either lip is now within 0.2 mm at the median, and nine in ten frames are within 0.7 mm. The same method did not improve the other structures (`docs/film.md`).
- **Velum.** Traced as a shape that can rise, bend, and shorten. Its rear edge had been drawn 3.5 mm too far back, and is now within 0.5 mm of the marks. The port reads 0 in nearly every stop and fricative and 0.2 to 0.6 cm in /n/, so open and shut no longer overlap. One opening command per /n/, through a velum with a natural frequency of 30 rad/s, follows the opening to within 0.02 to 0.05 cm2 in the sentences. Opening starts 0.04 to 0.3 s before the tongue closure. In hə'nɛ the velum is open from before the word, and one command follows it less well (0.13 cm2). The upper surface of the velum is not visible in any frame.
- **Rear pharyngeal wall.** Follows the spine, which moves up to 3 mm against the upper jaw. What is left over is 0.2 mm.
- **Pharynx.** The tongue body and jaw explain most of the tongue root's position (left over: 0.09 to 0.19 cm of 0.44 to 0.59 cm). With the first lip traces, protrusion seemed to improve the predicted F2 (6.4 to 4.5%). With the corrected ones neither protrusion nor what is left of the tongue root changes the error for F1 or F2 by more than 0.6 percentage points, so that earlier result is withdrawn.
- **Larynx.** Followed as a pattern around the arytenoids. It moves over about 1 cm: lowest in /u/, highest in /æ/. Its height hardly varies with F0 within the sentences (r = 0.17 and 0.19). In the average of all frames aligned on the larynx, the space above the vocal folds is visible and puts the glottis 7.3 cm below the reference point. Fits to the formants alone, on two halves of the vowels, gave 7.0 and 7.6 cm.
- **Scale.** 28 pixels per cm, from the calibration grid at the end of the film, which [the ATR manual for the x-ray film database](https://results.atr.jp/35th/techreport/TR-H-0116/TR-H-0116.pdf) (Munhall, Vatikiotis-Bateson, and Tohkura, 1994) gives as 1 cm. The height of the lower jaw at the incisors gives 26.2 (25.0 to 27.4 for one standard deviation of published adult male values), and the distance from C4 to C6 gives 27.7 (25.5 to 30.3). 28 is kept, with an uncertainty of about 7% on all lengths, because the magnification between the grid's plane and the vocal tract is not known.

### Breathing and voice
- A three-mass vocal fold model turns lung pressure and laryngeal muscle activation into F0, open phase, and level. F0 rises 1.4 to 2.8 Hz per cm H2O, at the low end of what people show, and the source rises 16 dB from 3 to 9 cm H2O.
- F0 and loudness in the film are reproduced by two signals, lung pressure and cricothyroid activation. The synthesized F0 is within about 2% of the film's.
- Cricothyroid activation alone gives most of the F0 variation (median 95% in the items, 96 to 97% in the sentences). Pressure alone gives a third in the items and 18 to 29% in the sentences.
- **Cycle-to-cycle variation.** Two sources were switched on one at a time in the vocal fold model. Irregular firing of motor units (scheme of Manríquez et al., 2019) gives 0.17% jitter and slow drift: neighboring cycles go together (correlation 0.74) and 79% of the variation is below 15 Hz. Airflow noise gives 0.2 to 0.5% jitter that alternates between cycles (correlation -0.5, 6% below 15 Hz). Jitter alone cannot tell the two apart, and the correlation between cycles can. Changes in the tissue and left-right asymmetry are not modeled.
- With pressure held to slow changes, F0 is still matched, but loudness is off by 3.4 dB. The fast pressure changes in the fit therefore probably stand for adjustments of the larynx that the model does not yet separate from breathing.

### Muscles
Ten muscles can move the jaw and tongue in place of position commands (`docs/muscles.md`).

- They follow the film closely, which ten muscles for five coordinates would be expected to do. No muscle recordings entered the fit, and two of four published patterns come out of it: the posterior genioglossus is most active in high front vowels, and the hyoglossus in low back ones. The styloglossus and anterior genioglossus do not match (published: high back and high front vowels; here: /ɑ/).
- The film fixes the pattern of tongue muscle activity across items (r = 0.89 to 0.99 between solutions) but not its overall level. Stiffness depends on that level, so it needs a load experiment.
- One constant set of activations per phoneme follows the film to within 0.3 to 0.5 mm, and constant position targets do nearly as well (0.4 to 0.7 mm). Planning the path moment by moment is not needed to explain the film.
- **Controllers with muscles.** Seven facial muscles were added for closing, protruding, and spreading the lips, and all four control laws can now command activations. DIVA learns the 26 film items as closely (0.5 to 1.2 mm at the median per articulator) and about as fast as with position commands.
- Responses to a shifted F1 are nearly the same for both kinds of command (21 and 23% of the shift, 10 ms apart). A pull on the jaw tells them apart: tensing opposing muscles cuts the movement by 45% before feedback can act, at eight times the effort.
- State feedback with an auditory delay of 100 ms starts to ring at 10 Hz when it acts through muscles at the same gain.
- The peripheral orbicularis oris follows the film's lip protrusion: 40% in /u/, 23% in /ʊ/, and under 3% in /æ/ and /ɛ/. In /æ/ and most /ɛ/ the traced lips are up to 2.6 mm farther back than the model can move them, so the model keeps them about 1 mm too far forward. Lip spreading cannot be recovered: the film is a side view, and 3 mm of spreading changes the formants of front vowels by at most 1.5%.

### Synthetic sound
Mean difference from the recording in 36 mel bands (dB). Settings were chosen on 8 items.

| Synthesizer | 18 other items | Sentences |
|---|---|---|
| First version | 8.1 | 8.1 |
| New source and noise | 7.8 | 7.5 |
| The same with the recorded loudness | 7.3 | 7.6 |
| Vocal fold model, driven by its control signals | 8.0 | 7.9 |

These values rose by 0.1 to 0.4 dB when the sound events were marked again and the model refitted, and the settings were not chosen again. Before the first retracing the three newer versions were at 7.0, 6.5, and 7.1 on the items.

### From items to sentences
Postures measured in the items, compared with the same phonemes in the sentences: correlations of 0.57 to 0.83 in vowels and 0.54 to 0.70 in consonants. The jaw's range in vowels is about half that of the items. Paths built only from item postures and articulator dynamics correlate 0.3 to 0.8 with the film. Targets learned from isolated items carry over in part, and connected speech needs reduced targets.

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
At closure onset no visible articulator depended on the vowel (slopes -0.04 to 0.10). At release the tongue body and lips had moved toward it (0.58 and 0.69), and the jaw little (0.14). A consonant that lets the vowel through predicts held-out tongue paths better than one fixed posture per phoneme (0.184 against 0.223 cm). Letting each articulator leave at its own time does nearly as well (0.198 cm), so the film hardly separates these accounts.

## Limits
- One talker, one token per item, 33 ms frames, 30 ms alignment uncertainty, and no perturbations. The film shows what a control model must produce, not how it was learned.
- The glottis is placed from an average of aligned frames, not seen in single frames. Contact between tongue and palate during closures is imposed from the sound. The marks used to check the tracing and the sound events were made by an AI system from images and spectrograms. No person has checked them. The velar opening is in assumed units, because its width is not visible from the side.
- Lung pressure is relative: the recording level is unknown, and the median was set to 7 cm H2O. Whether the recording had automatic level control is not known.
- The vocal fold rules follow Titze and Story (2002) as recalled, not checked against the paper. Tissue constants are from Alzamendi et al. (2022). Tissue stiffness was halved and length raised to 1.8 cm to reach this talker's F0, so those values are not measurements.
- Recovery was tested with the model that generated the data. Real people may differ in ways the model lacks.
- Gains of the state-based schemes and the tactile gain were adjusted after the first runs of the load experiment. `PREDICTIONS.md` was written before and not changed.
- The tongue muscles act on a rigid tongue body, and forces and stiffness are assumed, for the face as well. The sentences have not been run with muscle commands.

## Future work
**Tissue thickness from x-ray density.** The outlines use only edges, but the brightness of the film also holds information about depth. The logarithm of the transmitted intensity is roughly the sum of attenuation times path length along the beam. After the layers of the skull and jaw are removed, what remains may therefore estimate the relative side-to-side thickness of the velum and tongue, and the width of the airway. This has not been tried.

- *Use:* the area function now assumes the width of the airway. A measured relative width would replace part of that assumption, and could give the velar opening a second dimension. A tongue that keeps its volume must widen when it shortens, so a change in thickness would also test the muscle fits, which now fix the pattern of activation and not its level.
- *Checks:* formants of the resulting area functions against the recording, and brightness of regions that do not move.
- *Limits:* exposure and the response of the film are unknown, as are the beam energy and the amount of scatter. Overall brightness changes between frames, and the video is compressed. Soft tissues attenuate x-rays almost equally, so density cannot tell one muscle from another. Only relative thickness could be recovered without a reference of known size in the picture.

## Run
Python 3.12 and `pip install -r requirements.txt`. The film is not in this repository. Film scripts read the folder named by `FILM_DATA` (default `data/film`), which needs `I.npy` (gray frames, 0 to 1) and `a.wav` (sound, mono), both made from the film with ffmpeg. The film and its annotations are the Hugging Face dataset `satrajit/ken-stevens-xray-film`, public; everything else in that folder is written by the scripts.

1. Tracing: `film/track_rigid.py`, `film/track_soft.py`, `film/track_body.py`, `film/track_velum.py`, `film/track_lower_lip.py`, `film/steady.py`, `film/layers.py`, `film/track_airway.py`, `film/track_tongue.py`, `film/track_lip_outline.py picture`, then `trace` and `check`, `film/track_velum_shape.py rows`, `film/track_rear.py jawless`, then `hyoid`, `trace`, and `check`; `film/outline.py` joins them, `film/compare_marks.py` measures the distance to the marks in `film/marks/`, `film/overlay.py OUT.mp4` draws them on the film, and `film/export_dataset.py FOLDER` writes the annotation files
2. Timing and checks: `film/events.py`, `film/mark_events.py FOLDER` (sound events, rerun after a change of rule in `film/landmark_rules.py`), `film/sync.py`, `film/formants_from_film.py`, `film/traced_shapes.py`, `film/scale_check.py`, `film/formant_check.py`, `film/pharynx_lips.py`, `film/velum_fit.py`, `film/coarticulation.py`
3. Model without the film: `control/forward.py`, `experiments/validate.py`, `experiments/perturb.py E12|E34`, `experiments/aero_exp.py`, `experiments/voice_variation.py`, `experiments/closure_rule.py`, `pytest tests`
4. Fits: `film/fit_controller.py film|audio`, `film/fit_sentences.py`, `film/optimize.py 0|1 film`, `film/optimize_items.py 0|1|2 3`
5. Voice and sound: `film/voice_fit.py`, `film/tune_sound.py`, `film/eval_sound.py 0 1`, `film/transfer.py`, `film/render.py OUT.mp4`, `film/figure2.py OUT.png`
6. Muscles: `film/muscle_fit.py fit|redundancy|steps`, `film/figure_muscles.py OUT.png`; in the loop: `control/forward.py spread`, `experiments/muscle_control.py film 0|1|2|3 4`, then `join`, `shift`, `adapt`, `load`, and `spread`, `experiments/figure_muscle_control.py OUT.png`
7. Talkers: `people/check.py`, `people/recover.py`, `people/public_data.py` (needs `data/public/byTrial_4_23_21.csv` from [blab-lab/postMan](https://github.com/blab-lab/postMan)), `people/session.py FOLDER`
