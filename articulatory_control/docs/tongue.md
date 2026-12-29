# The tongue: contour, simplified shape, and a tongue that deforms

Every mark and trace here was made by an AI system from the film and has not been checked by a person. Distances between marks and traces come from the same method, so they show how well the trace repeats the marks, not how accurate either one is.

## Contour (`film/free_contour.py`, `film/underside.py`, `film/outline.py`)
The tongue is one free contour on single frames, from the vallecula over the blade to the tip, and then down the underside. Earlier traces followed rays from a center, combined neighboring frames, and smoothed over time. They lost more than half of the fast movement in the sentences and drew the blade too domed.

- **Tip.** A corner, the foremost point of the upper surface. It shows in motion, when a frame is subtracted from one in which the tongue has moved. The film's blur is too large to tell a round tip from a triangular one in a still picture.
- **Underside.** Runs from the tip down and back along the front border of the tissue, at 69 degrees below the horizontal at the median, toward the mental spine, where the genioglossus starts. The mental spine is a bright knob on the inner side of the chin in the average of all frames aligned on the jaw (within about 1.5 mm).
- **Bone.** The traced contour first ran into the lower teeth or the chin in 274 of 1,594 frames, by more than 1 mm in 59. The jaw's position holds to 0.4 mm in those frames, so the contour was wrong. It is now kept behind the bone.
- **Hidden middle.** The upper molars hide part of the upper surface. There the contour follows the neighboring frames and is marked as inferred.

| Distance from the marks on frames that the trace did not learn from, mm (median, 90%) | Public trace of December 26 | Free contour |
|---|---|---|
| 40 closures, upper surface | 1.55, 4.66 | 0.35, 1.09 |
| Blade | 1.04, 3.49 | 0.34, 0.90 |
| Tip | 4.68, 6.26 | 0.32, 1.20 |
| Middle hidden by the molars | 3.49, 4.98 | 0.57, 2.06 |
| Fast movements | 1.29, 6.25 | 0.68, 1.96 |

30 frames per second set a limit. A movement of 9 mm within one or two frames is known only at its ends, and a movement within a frame shows as blur.

## How few numbers describe it (`film/spline_tongue.py`, `film/tongue_shape.py`)
Cubic splines with one set of knots for all frames, tested on parts of the film that were not used to place the knots. With knots placed where the data ask for them, mostly at the blade and tip, nine control points stay within 0.6 mm for nine tenths of the contour (0.5 mm in closures). Evenly spaced, about eleven are needed. Weighted control points (NURBS) help with eight points and little beyond that.

The tract model needs movements that a controller can command. Its tongue keeps four numbers and the jaw, and a quadratic shape learned from the single items corrects the disk and blade. On the sentences, which it did not learn from, it follows the contour to 0.36 mm at the median and 1.0 mm for nine tenths (0.9 and 2.6 mm without the correction).

## A tongue that deforms (`vt/hydrostat.py`, `film/fit_hydrostat.py`)
A finite element mesh of 120 elements fills the midsagittal plane between the contour, the jaw, and the hyoid, following the approach of [Perrier, Payan, Zandipour, and Perkell (2003)](https://doi.org/10.1121/1.1587737). The jaw end moves with the traced jaw and the hyoid end with the traced hyoid.

- **Volume.** A tongue keeps its volume, not its midsagittal area. In the film the area between the contour, chin, and hyoid varies by 6.7% (standard deviation), from 21 to 27 cm2. A plane model with constant area cannot follow that. Here each element has a width that follows from constant volume, and a stiffness against changes of width.
- **Muscles.** Posterior and anterior genioglossus, styloglossus, hyoglossus, verticalis, superior and inferior longitudinal, as in the paper, plus the transverse and the mylohyoid. The verticalis, transverse, and superior longitudinal have front and back parts. These were separated after nine frames showed that one part could not give the flat blade and raised tip of /t/.
- **Constants from the literature, not from the film.** Tissue at rest has a shear stiffness of 2 kPa. Full activation gives 100 kPa, which is 22 N per cm2 of muscle with about half of the tissue belonging to one muscle. Tension falls when a muscle is short.
- **Rest.** The median contour of the pauses between the words. This is a pause in speaking, not a tongue without muscle tone, which the film does not show.
- **Effort.** Among the activations that follow the contour, the fit prefers the smallest. The first runs had half the force and hardly any cost on effort, and asked for up to 100% of the inner muscles.

### Fits to the film
| | 90 sounds | 243 frames of the sentences |
|---|---|---|
| Surface from the traced contour, mm (median, 90%) | 0.40, 1.24 | 0.45, 1.38 |
| Highest activation in a frame (median, 90%, largest) | 16, 29, 40% | 14, 28, 54% |
| Smallest element, compared with the smallest at rest | 0.83 | 0.81 |

Nine of these frames were seen before the muscles were divided into front and back parts. The tissue constants were not fitted, so the other frames did not set anything. No element folds.

These distances show that the mesh can take the traced shapes. They do not show that the activations are right. Three checks go further:

- **Room left by the contour.** With an error of 0.5 mm in the contour, the transverse (front), superior longitudinal, and mylohyoid stay nearly open. The genioglossus, back transverse, styloglossus, and hyoglossus are fixed to within 5 to 7 percentage points, if tissue and force are as assumed.
- **Recorded muscle activity.** [Waltl and Hoole (2008)](https://www.phonetik.uni-muenchen.de/~hoole/pdf/waltlhoole_issp2008-105.pdf) and [Alfonso, Honda, and Baer (1983)](https://www.coli.uni-saarland.de/Phonetics/icphs/ICPhS1983/p10.2_390.pdf) describe recordings from tongue muscles in vowels.

| Muscle | Recorded (read) | Here |
|---|---|---|
| Posterior genioglossus | High in /i/, /e/, and /u/, not in /æ/ | Agrees: 33% in /i/, 34% in /u/, 0 to 1% in /ɛ æ ɑ ʊ/ |
| Hyoglossus | High in back vowels, most in /ɑ/ | Agrees in part: 12% in /ɑ/, but 15% in the one /u/, and 0 to 4% in front vowels |
| Styloglossus | High back vowels | Agrees: 12% in /u/, 2% in /ɑ/, 0 to 4% in front vowels. In the rigid tongue it was largest in /ɑ/ |
| Anterior genioglossus | Front vowels | Does not agree: 0 to 3% everywhere, most in /ɑ/ |
| Mylohyoid | More in front than in back vowels | Agrees: 17% in /i/, 1% in /ɑ/ |

Most vowels have one to three tokens in the film. /k/ and /g/ use the posterior genioglossus, back transverse, and styloglossus, as expected, but weakly in some words (under 10%). A closure command probably aims beyond the palate, and the pressure against the palate does not show in the contour.

- **A part of the contour kept out.** Shown only the rest of the contour, the mesh fills in the root to 2.2 mm at the median and the blade with the tip to 2.8 mm. The average contour gives 3.3 and 5.1 mm. A linear prediction learned from the other words is better than the mesh (0.7 and 1.3 mm). Smallest effort and passive tissue alone therefore do not explain how this speaker coordinates the parts of the tongue.

### One command per phoneme with this tongue (`film/shared_tongue.py`)
One set of 12 activations per phoneme, with a posture of the jaw and hyoid, was learned from the single items and used in the sentences without refitting. A network stands in for the mesh at rest (0.24 mm from solved shapes of the film that were kept out). Predictions D1 to D4 were written first, after one trial run. Mean distance from the traced surface, mm:

| | Deformable tongue | Rigid tongue with muscles | Still tongue |
|---|---|---|---|
| Items used for learning (own commands for each item: 1.5) | 1.8 | 2.2 | 3.6 |
| Items left out | 2.0 | 2.4 | 3.8 |
| Sentence 1 | 3.1 | 3.5 | 3.9 |
| Sentence 2 | 3.8 | 3.8 | 4.6 |

The two models are not matched in every respect: the rigid one was fitted to articulator positions and formants, the deformable one to the contour.

- **D1 held.** Items left out are 12% worse than the learned ones.
- **D2 held.** Better mechanics do not repair the sentences. New commands lower the error to 2.1 and 2.6 mm, new timing only to 2.8 and 3.5 mm, and both together to 1.7 and 2.0 mm. (Learned again with the network that also knows shapes in contact.)
- **D3 held in part.** See the table of recordings above. The hyoglossus is as high in the one /u/ as in /ɑ/.
- **D4 failed.** The tongue body does not slide forward in every /k/ and /g/. In the film it moves toward the next vowel, forward by 4.5 mm before /ɛ/ and back by 3 and 11 mm before /ɑ/, and stays within 1 mm in final /k/ after /ɛ/. The model moves the same way but about half as far. Closures last two to five frames, so these are rough values.

What the film can settle: which commands produce its postures, and that one command per phoneme is not enough for connected speech. What it cannot settle: the level of activation, whether opposing muscles are tensed, the constrictors, and anything beside the midline.

## Sound from the deformable tongue (`vt/airway.py`, `film/airway_fit.py`, `film/tongue_sound.py`)
The widths of the airway are read off the surface of the mesh on the same gridlines as in the earlier tract model. A linear correction per gridline, learned from the frames of the single items, stands for what the mesh does not have (epiglottis, hanging soft palate, floor of the mouth). Six acoustic constants were fitted to 27 vowels of the items.

| Median error against the recording, % (F1, F2, F3) | Mesh | Traced airway |
|---|---|---|
| Vowels of the items, kept out in halves | 3.5, 4.0, 5.3 | 2.0, 3.6, 8.4 |
| Sentence 1 (nothing was fitted to it) | 8.7, 8.7, 4.9 | 6.8, 7.0, 3.9 |
| Sentence 2 | 7.8, 7.8, 9.5 | 6.5, 7.2, 10.1 |

- **S1 held for the items and failed for the sentences**, where the error is about twice as large. Most of that is also there when the traced airway itself is used, so it comes from the step from side view to area, not from the mesh.
- One rule was added after the first look at the sentences: the learned correction alone may not close the airway. It lowered F1 errors in /w/ and /oʊ/ from 55% to under 20%.
- For the synthesis, the airway counts as closed where the tongue is within 1 mm of the palate, because neither the trace nor the network is better than that.
- Mean distance between the spectra of the synthesis and the recording: 7.9 and 8.0 dB with commands fitted to the film, against 7.5 and 8.5 dB for the earlier synthesis, whose paths were fitted to the formants as well. With target regions it is 9.3 and 10.0 dB, and with fixed commands 9.8 and 10.2 dB (`results/tongue_sound.json`). Breathing, glottis, soft palate, and lips are the same in all of them. Judged by spectra only: the sound was not listened to.

## Sound of the sentences, corrected (`vt/timedomain.py`, `film/say.py`, `film/tongue_fit_sound.py`)
A listener found that the sound described above does not sound like the sentences. The mean distance between spectra had hidden closures that leaked, bursts that were missing, an /l/ that turned to noise, too much high frequency, and vowels that sound like other vowels. The checks are now made sound by sound (`film/sound_check.py`):

- *Intelligibility measure* (extended short-time objective intelligibility, [Jensen and Taal, 2016](https://doi.org/10.1109/TASLP.2016.2585878)), 0 to 1, with the film's sound as the reference. Written here from its definition.
- *Nearest sound*: how often a segment of the model is closest, among all segments of the film's two sentences, to one of the same phoneme.
- *Level* below and above 3.5 kHz per segment, against the film's.

| | uses of the sentences' own sound | intelligibility measure, sentences 1 and 2 | nearest sound right, vowels and consonants | tongue, mm |
|---|---|---|---|---|
| film rebuilt from pulses, noise, and a filter | everything | .83 .83 | 100% 100% | |
| before, fitted to the picture | pitch, pressure | .27 .26 | 36% 24% | 1.6 2.1 |
| before, target regions | pitch, pressure | .19 .23 | 32% 14% | 3.6 3.7 |
| **now, fitted to the picture alone** | timing, pitch, pressure | **.45 .45** | **60% 40%** | **1.1 1.2** |
| now, the same with one command per sound | timing, pitch, pressure | .43 .40 | 40% 29% | 1.6 2.1 |
| now, target regions from the single words | timing, pitch, pressure | .35 .36 | 32% 33% | 3.6 3.7 |
| now, fitted to picture and sound | also the spectrum | .50 .51 | 80% 38% | 1.7 1.6 |
| now, fitted to the sound alone | also the spectrum | .51 .50 | 84% 38% | 2.9 3.0 |
| now, earlier rigid tongue | also the formants | .48 .48 | 84% 38% | |

**What each version shows.** The versions that use the sentences' spectrum show what this vocal tract can do, not what a controller predicts. The version from the picture alone is the fairer test of the tract model. It still takes from the sound when consonants close and open, when the voice is on, the pitch, and the level of the vowels, and one fixed filter for the average spectrum. Only the version with target regions has its tongue commands from other utterances, and it still has the timing, lips, and larynx height of the film.

The film's own sounds find another token of the same phoneme in 39% of cases, so the last columns are not a scale from 0 to 100. The random parts of the source move them by several points from run to run. No person has rated these sounds yet.

What changed:
- **The sound is computed in time.** The airway is a chain of tubes with yielding walls and a nasal branch, driven by lung pressure through the three-mass vocal folds, which feel the pressure above them. Pressure behind a closure, bursts, and breath after a release follow from this and are not added by rule.
- **Closures are set by the film's sound.** The contour is good to about 1 mm, which cannot say whether an airway of a few square millimeters is open. So the closing and opening moments of consonants come from the marked events in the sound, the opening speed from Stevens, *Acoustic Phonetics* (1998; values as recalled, not checked against the book), and the area in fricatives is fixed. This holds for every "now" row, the target regions included.
- **A muscle command every 25 to 30 ms** instead of one per sound. From the picture alone, this brings the tongue from 1.6 and 2.1 mm to 1.1 and 1.2 mm, and the sound improves with it: the movement within a sound matters.
- **In some versions the commands are fitted to the sound too.** They bring the envelope of the spectrum in vowels, glides, /l/, and nasals to the film's, 150 to 3,600 Hz. The tongue then stays within 1.7 mm of the film. A few areas of the speaker (throat, larynx tube, nose) are fitted along with them.
- **Assumed, because a side view cannot show it:** passages beside the tongue in /l/ (0.4 cm^2), the width of the lips (one factor per phoneme and sentence, fitted), a space under the tongue in the r of "her" (fitted, or about 1 cm^2 in the version from the picture alone), an enlarging throat in voiced stops (130 cm^3 per s), and firmer closing of the folds under oral pressure.
- **One fixed filter** gives both sentences the film's average spectrum in vowels. It stands for the recording and the voice together.

What it says about control: the fit to the sound alone reaches the sound at least as well, with a tongue 2.9 to 3.0 mm from the film's. So many tongue shapes give nearly the same sound, and the sound does not single out this speaker's. In a DIVA-like controller the auditory target fixes the vowels, and something else has to choose the posture.

**Where the rest is lost (`film/fault_rank.py`, `film/free_tube.py`).** The film's envelope was put into one stretch of the model's sound at a time, with the model's own source. The middles of the sounds cost more than the 35 ms next to consonants. The most costly were /v/ in "of", the /n/s, "her", and the vowels of "Ken", "soggy", and "on" in the version fitted to picture and sound, and "blood", "her", and "yellow" in the version from the picture alone. After that ranking, /v/, /s/, and the last /z/ were corrected (narrower lips, less low-frequency noise at the teeth, open folds). With the film's envelope everywhere, the model's source reaches .73 and .67. An airway free to take any shape reaches only .52 and .52, so in the version fitted to both, the tongue is no longer the main limit. What is left is in the consonants, in /n/ (the film has 8 dB more near 1 kHz; the model's nose has no sinuses), and in the voice. "Her" is still wrong from the picture alone: its low third formant needs a space under the tongue that the side view does not give. The target regions keep their wrong vowels, because the single words do not contain all of the sentences' sounds, and the regions are wide.

## Target regions instead of fixed commands (`film/regions.py`, `film/region_check.py`)
In DIVA the target of a sound is a region in auditory and somatosensory space ([Guenther, 1995](https://doi.org/10.1037/0033-295X.102.3.594)), and the commands depend on the region and on the posture before it. One fixed command per phoneme failing in the sentences does not speak against that. So each phoneme got a region from its tokens in the single items: mean and spread of F1 to F3 (vowels), of the degree and place of the constriction at the front, at the body, and in the pharynx, and for stops and nasals a contact force of 1 to 4 kPa cm, which is assumed because the film does not show it. Commands are the smallest change from the command before that brings the tongue into the region. The weights were set beforehand. The regions hold 250 numbers and the fixed commands 256, for the same 16 phonemes. The regions were measured, not fitted to the contour.

Mean distance from the traced surface, mm. The half-width of a region is one standard deviation of its tokens (in brackets: half of that).

| | Items left out | Sentence 1 | Sentence 2 |
|---|---|---|---|
| Fixed command per phoneme | 2.0 | 3.1 | 3.8 |
| Regions, from the past only | 2.4 | 3.6 (3.0) | 3.8 (3.8) |
| Regions, planned for the whole sentence | 2.4 | 3.6 (3.1) | 3.7 (3.7) |
| Regions, planned, smallest movement of the surface (added later) | 2.2 | 3.3 (3.0) | 3.5 (3.6) |
| Middles of the regions as points | 2.2 | 3.1 | 3.8 |
| Regions in formants only for vowels | 2.5 | 3.7 (3.2) | 4.1 (4.2) |
| Regions in constrictions only | 2.3 | 3.6 (3.1) | 3.8 (3.8) |
| *Fitted to the film:* nearest path inside the regions (added later) | | 2.0 (2.3) | 2.6 (3.0) |
| *Fitted to the film:* nearest path without regions (added later) | | 1.6 | 2.1 |

The two fits to the film have a command for every sound and a cost of effort that keeps the highest activation of a frame near 15%, as in the fits to single frames. The first version of these fits, like the refitted commands in the section above, hardly counted effort and asked for up to 85% of a muscle. Their errors are about the same (2.0 and 2.6 mm inside the regions, 1.5 to 1.7 and 2.1 to 2.2 mm without), so the excess activation was not needed. The fixed commands learned from the items reach 50%, with typical peaks near 30%, and the commands found from the regions 26%, with typical peaks of 10 to 15%.

- **R1 failed, narrowly.** Regions are 17% worse than fixed commands on items left out (predicted: within 15%).
- **R2 failed.** Regions do not lower the error in the sentences.
- **R3 held.** Formants alone give similar formants but a worse contour, by 5 to 8%.
- **R4 failed.** The middles of the regions do as well as the regions.
- **R5 failed.** Planning ahead changes little.
- **R6 failed.** Letting short vowels miss their region did not lower the error by 10% (2.9 to 2.9 mm and 3.1 to 3.1 mm in the vowels).

The regions are not the main problem. A path inside them, chosen with the film in view, comes within about 0.5 mm of the best path without regions. In the film itself, the vowels of the sentences meet the limits of the regions in 82% of the measures at two standard deviations, against 96% for vowels of the items kept out (consonants 71 to 81%, against 75%; `results/region_check.json`). What fails is the rule that picks one posture inside a region. Neither the smallest change of muscle activity, nor the smallest movement of the surface, nor planning ahead picks the one that the film shows. The film therefore agrees with target regions as limits on what a speaker does, but it does not show how this speaker chooses within them.

Limits of this test: most phonemes have one to seven tokens, and /ə, ɛ, ɑ, t/ more. Regions of rare phonemes borrow their spread from their class. Sounds that the items do not have (/w, ð, v, ʃ, l, ɔ, ʌ/ and the diphthongs among them) have no region, and the tongue passes over them. Lips and larynx height come from the film in every version.

### Which sounds cause the error, and a preferred posture inside a region (`film/region_coverage.py`, `film/posture_choice.py`)
Sounds that the single words do not have hold 12% of the frames of sentence 1, with errors of 7 to 9 mm, and 41% of sentence 2, with errors near 4.3 mm. In the sounds that they do have, fixed commands are 2.4 and 3.3 mm off, regions 2.8 and 3.3, and the best path inside the regions 1.5 and 2.1. So the conclusion above needs a correction: in sentence 1 the commands from single words carry over nearly as well as to left-out words (2.0 mm), and most of the error comes from sounds that were never learned.

Three simple rules for choosing the posture inside a region, with one to three fitted values each (covered sounds, mm, sentences 1 and 2):

| values learned from | plain regions | stored command | habitual posture | unequal costs |
|---|---|---|---|---|
| single words | 2.77 3.22 | 2.59 3.41 | 2.79 3.51 | 2.79 3.88 |
| sentence 1 (tested on 2) | | 3.22 | 3.61 | 3.53 |
| sentence 2 (tested on 1) | | 2.62 | 2.88 | 2.71 |

Starting from a stored command, as DIVA's feedforward part does, helps sentence 1 by 6% and not sentence 2 (C1 half held). A habitual posture does not help (C2 held). Unequal costs help the single words by 4 to 5% and nothing else (C3 nearly held). No rule closes half of the gap to the best path inside the regions (C4 held), and values from one sentence hardly help the other (C5 failed). Runs that combine the rules, and runs with words left out, were not finished.

A limit on all such rules: the same sound in the same surroundings differs by 1.4 mm between two tokens, and in other surroundings by 3.1 mm. Any rule that knows only the sound cannot do better than about 2.2 to 2.4 mm (`film/token_spread.py`). In sentence 1 the stored commands are close to that. What is missing is the influence of the neighboring sounds, not a better posture per sound.

## Pressure on the palate (`experiments/palate_pressure.py`)
The contour shows where the tongue is, not how hard it pushes. Commands were solved on the mesh itself in two versions, one that presses on the palate with at least 1 kPa cm (about 0.1 N per cm of width) and one that only just touches. The jaw was then lowered in steps of 1 mm with the commands unchanged.

| Closure after vowel | With pressure: still closed at a jaw lower by | Just touching: open from |
|---|---|---|
| /t/ after /ɑ/, /ɛ/ | 6 mm, 6 mm (end of the test) | 2 mm, 1 mm |
| /d/ after /ɑ/ | 5 mm | 2 mm |
| /n/ after /ɛ/ | 6 mm | 1 mm |
| /k/ after /ɑ/, /ɛ/ | 6 mm, 6 mm | never fully closed |
| /g/ after /i/ | 5 mm | 3 mm |

- **P1 held.** A pull of 1 N lowers the jaw by 4.7 mm with little co-contraction (2.6 mm with strong). Closures with pressure hold there, and closures that only touch do not.
- The pressure costs little. No muscle goes above 21%. This is the likely reason why closures looked almost effortless in the fits to the contour: a contour gives only the least force that reaches the palate.
- /k/ loses about 0.1 kPa cm per mm of jaw lowering, and /t/, /d/, and /n/ 0.1 to 0.25. The body of the tongue probably follows the jaw less than the blade does.
- This was solved at rest, without the time course of the closure.

## Loads and shifted formants in held vowels (`experiments/deformable_loads.py`)
The controller has the region targets, a somatosensory delay of 40 ms, and an auditory delay of 100 ms, with the gains of the earlier model.

- **P2 held in its first half.** With 1 N on the jaw, which moves 4.7 mm, the highest point of the tongue goes down by 2.2 mm in /i/, 1.3 mm in /ɛ/, and 0.5 to 0.9 mm in /æ ɑ ʊ/. F1 rises by 22% in /i/ and 5 to 8% in the others.
- **Its second half failed.** Feedback brings F1 in /i/ from +22 to +19.5% after 600 ms and does nothing in /ɛ/ and /æ/, because the vowel is still inside its region. With region targets, a load that leaves a sound inside its region calls for no correction.
- **P3 held for /ɛ/** with hearing alone: 20% of an F1 shift of +25% after 0.9 s, starting after 170 ms (rigid tongue: 21% and 175 ms). With somatosensory feedback as well, the response to that shift falls to 1%, because the constriction leaves its region and is pulled back.
- **The answer depends on where the vowel sits in its region.** In /æ/ and /ʊ/ the produced F1 is below the middle of the region. F1 heard 25% higher gets a response of 4 to 5%, and F1 heard 20% lower one of 20 to 29%. With point targets both directions get a response (16 to 53%). The regions of /æ/ and /ʊ/ rest on one token each, so the sizes are examples. A speaker's own vowels could test this with the browser page for shifted feedback: responses should be smallest for shifts that move a vowel toward the middle of its own range. This has not been compared with recordings.

### What a session with shifted feedback would need to test this
The prediction needs the speaker's own regions, so a session has to measure them first. Nothing here changes the browser page.

- **Baseline.** At least 30 unshifted trials per vowel, spoken over the whole session and not only at the start, for two vowels with different spread. They give the middle and the spread of F1 and F2. About 30 trials fix the middle to within a fifth of the spread.
- **Shifts by position.** In each shifted trial, F1 measured in the first 100 ms (before any response is possible) says where in the region the trial started. Shifts go toward the middle and away from it, in random order, with unshifted trials between them.
- **Two sizes.** One shift smaller than the half-width of the region (about 5% of F1) and one well beyond it (20 to 25%). A point target predicts responses in proportion to the shift. A region predicts almost none to the small shift, and less to a shift toward the middle than to the same shift away from it.
- **Number.** If single responses scatter by 4% of F1 (assumed) and the two directions differ by 4%, as between the simulated +25 and -20% in /æ/, about 16 trials per condition are enough. For half that difference it takes about 65.
- **Timing.** Responses are read 0.5 to 0.9 s after onset, so vowels have to be held for a second.
- **A limit.** A spread measured in single words may be wider than the region that the speaker corrects to. The width should be fitted from the responses as well, and compared with the spread.

### What is missing
- The mesh has contact with the palate but not with the teeth, and in /g/ its front lies slightly inside the lower teeth.
- In the loop, a network stands in for the mesh. It is 0.24 mm from solved shapes of the film that were kept out, and 0.8 mm from shapes in contact, and it misjudges contact forces by up to 1 kPa cm. The closures under load were therefore solved on the mesh.
- The jaw is one mass on a spring. Tongue muscles that start on the jaw do not pull it, and opposing muscles are not tensed on purpose.
- The plane shows no groove, no bracing of the sides against the teeth, and no side channels, which /s/, /ɚ/, and /l/ need.
- Whether muscles are pulling against one another cannot be seen in a posture. It needs loads or recordings from muscles.
