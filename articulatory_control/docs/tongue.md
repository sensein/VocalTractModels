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
- **D2 held.** Better mechanics do not repair the sentences. New commands lower the error to 2.3 and 2.6 mm, new timing only to 2.8 and 3.5 mm, and both together to 1.8 and 2.0 mm.
- **D3 held in part.** See the table of recordings above. The hyoglossus is as high in the one /u/ as in /ɑ/.
- **D4 failed.** The tongue body does not slide forward in every /k/ and /g/. In the film it moves toward the next vowel, forward by 4.5 mm before /ɛ/ and back by 3 and 11 mm before /ɑ/, and stays within 1 mm in final /k/ after /ɛ/. The model moves the same way but about half as far. Closures last two to five frames, so these are rough values.

What the film can settle: which commands produce its postures, and that one command per phoneme is not enough for connected speech. What it cannot settle: the level of activation, whether opposing muscles are tensed, the constrictors, and anything beside the midline.

### What is missing
- The mesh has contact with the palate but not with the teeth, and in /g/ its front lies slightly inside the lower teeth.
- It is not in the control loop and makes no sound yet. The control schemes and loads were run with the rigid tongue body.
- The plane shows no groove, no bracing of the sides against the teeth, and no side channels, which /s/, /ɚ/, and /l/ need.
- Whether muscles are pulling against one another cannot be seen in a posture. It needs loads or recordings from muscles.
