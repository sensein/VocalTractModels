# The film: what is known, and what was measured

## Read
- Speaker: Kenneth N. Stevens. Filmed at the Wenner-Gren Research Laboratory, Stockholm, 1962 (UCLA phonetics course page; Queen's University X-Ray Database, which lists the investigators as Stevens and Öhman and the speaker as a 38-year-old male native speaker of Canadian English).
- Publications named on the UCLA page: Öhman and Stevens (1963), JASA 35, 1889 (abstract); Stevens and Öhman (1963), STL-QPSR 2/63, 9-11; Perkell (1969), Physiology of Speech Production (MIT Press), described there as a detailed analysis of this film. A 2004 poster (Munhall, Tiede, Perkell, Doucette, and Vatikiotis-Bateson) revisited it.
- Perkell's (1969) measurements exist in print. No downloadable table of them was found, and the book was not read.
- Heinz and Stevens (1964), JASA 36, 1037: speaker-specific rules from lateral x-ray films to area functions gave F1-F3 within a few percent (abstract only; the speaker is not named there).
- Items: the Berkeley page (Johnson, A Course in Phonetics) lists 31 nonsense items and 2 sentences. The sound track matches that list in number and order by formants, closures, and frication; it was not listened to.

## Measured on the full film sent December 26
- 480 x 360, 1,741 frames, 58.0 s, 30.0 frames/s; no repeated frames. The handwritten counter advances by one per frame where it could be read. [the ATR manual for the x-ray film database](https://results.atr.jp/35th/techreport/TR-H-0116/TR-H-0116.pdf) (Munhall, Vatikiotis-Bateson, and Tohkura, 1994) gives 45 frames per second for the camera. How that fits with a counter that advances once per frame of a 30 frames/s copy is not resolved; the times here follow the copy.
- The manual also says that the midlines of the lips and tongue were painted with a barium adhesive, which is the bright line along the lips and tongue in many frames, and that lead pellets were attached to the corner of the mouth, the tongue tip, and the tongue dorsum. No pellet that moves with the corner of the mouth was found in 12 frames of this copy, so the spreading of the lips is still not measured.
- The last frame shows a calibration grid with a pitch of 28 pixels. The manual says the film contains a 1 cm grid for calibration. That puts the upper incisors 7.9 cm from the rear pharyngeal wall. `film/scale_check.py` compares two lengths with published adult means: lower incisor edge to the lower border of the jaw (118 px; 45.0 mm, SD 2.1, for Caucasian men, Burstone norms as cited in [PMC3244091](https://pmc.ncbi.nlm.nih.gov/articles/PMC3244091)) and the lower edge of C4 to the upper edge of C6 (61 px; 23.2 and 20.7 mm in front and behind, SD about 2, [PMC8867629](https://pmc.ncbi.nlm.nih.gov/articles/PMC8867629)). They give 26.2 and 27.7 px per cm. Magnification in those studies and in the film (about 10% at common distances) is not known and is not corrected.
- Picture and sound drift. The sound is 0.03 to 0.04 s ahead of the picture at 4 to 8 s, and 0.15 to 0.20 s late from 18 s on (five labial closures seen in both). Any timing read from this copy without correction is wrong by up to 0.2 s. Residual uncertainty is about 30 ms per item, and one frame is 33 ms.
- Visible: jaw, lips, tongue root and dorsum, hyoid, velum, rear pharyngeal wall, and the top of the larynx. After the skull and jaw layers are removed, the front of the tongue and its tip are visible too. The glottis is visible only in the average of frames aligned on the larynx.
- Formants: on synthetic vowels at the film's F0, linear prediction has no bias in F1 and a median error of 1.8% (0.9% for a fit at the harmonics). On the film's vowels the two methods differ by 1.3% in F1 at the median. Linear prediction was kept (`film/formant_check.py`).

## How the outline is traced
1. **Clearer frames** (`film/steady.py`). Each frame is averaged with up to three neighbors on either side after they are moved onto it along their optical flow. A neighbor counts only where it agrees with the frame, pixel by pixel, so quick closures are not blurred. Film grain falls by half. Each frame gets a quality weight from its grain, scratches, and sharpness; 8 of 1,672 frames are poor (weight under 0.5).
2. **Spine.** The vertebrae are aligned from frame to frame. Against the upper jaw they shift by up to 9 pixels (3 mm) and turn by up to 4 degrees.
3. **Rear pharyngeal wall** (`film/track_airway.py`). The place of the wall is predicted from the spine row by row, and the edge is searched for near it. What is left over after the spine is 0.6 pixels.
4. **Velum** (`film/track_velum_shape.py`). The rear edge and the thickness are traced together, and the tip is a moving point, so the velum can rise, bend, and shorten. Its lower surface toward the hard palate is a separate curve. A Kalman smoother in eight shape modes gives less weight to faint edges and poor frames.
5. **Port.** In the nasopharynx the airway behind the velum darkens in proportion to its width. The velum is drawn on the wall where nothing is dark there.
6. **Tongue.** Traced first on the clearer, combined frames, which lost fast movements. Since December 27 the surface from the tongue root to the tip is a free contour on single frames, with a corner at the tip and an underside toward the mental spine (`docs/tongue.md`).
7. **Rear of the tongue and epiglottis** (`film/track_rear.py`). From the soft palate down, the tongue is traced again to the vallecula, along the normals of a reference curve that moves with the hyoid. The picture used has only the jaw's shadow removed. The earlier trace used the difference from the average picture, where an edge disappears whenever the tongue is near its average position. The epiglottis is a separate structure with its own trace. Where air lies on both sides of it, the airway in the model counts both passages.

8. **Lips** (`film/track_lip_outline.py`, `film/local_edge.py`). Brightness falls off toward the edge of the x-ray beam, just in front of the lips, and this slope is measured and subtracted. Along each ray an edge is where the picture crosses a set share of the local step from lip to air, for three shares at once, and the step is judged against film grain instead of a fixed value. All candidate edges are kept. Continuity along the contour chooses first, a Kalman smoother joins the frames, and its prediction with its uncertainty then chooses again. A distant candidate is never ruled out, so a quick pout can be followed. Lips count as closed where no air shows between them.

### Check against marked points
An AI system marked points in 36 frames before any trace was drawn on them: 24 for the velum (`film/marks/velum.json`) and then 12 for all structures (`film/marks/tract.json`). The end of the velum was shifted once to agree with the first set, and the wall settings were chosen on the second set, so for the velum the second set is the independent test. Distances in mm, median (90th percentile), second set:

| Structure | Earlier trace | New trace |
|---|---|---|
| Velum, rear edge | 3.5 (4.1) | 0.5 (1.0) |
| Velum, front edge | 0.7 (1.3) | 0.6 (1.7) |
| Velum, tip to the nearest outline | 1.2 (1.7) | 0.8 (1.1) |
| Rear pharyngeal wall | 0.7 (2.1) | 0.5 (1.4) |
| Tongue dorsum | 0.5 (1.5) | 0.4 (1.2) |
| Tongue root | 0.4 (2.4) | 0.5 (1.7) |
| Larynx height | 0.5 (1.0) | 0.5 (1.0) |

Rear of the tongue: 30 further frames marked before any new trace was drawn (`film/marks/rear_tongue.json`), 15 for tuning and 15 for testing. The new trace of each frame was learned without that frame. Distances in mm, median (90th percentile):

| Part | Frames | Earlier trace | New trace |
|---|---|---|---|
| Tongue root, below the jaw | Test | 2.2 (9.1) | 0.7 (2.2) |
| Tongue root, below the jaw | Tuning | 2.7 (8.5) | 0.8 (2.1) |
| Tongue between the jaw line and the soft palate | Test | 0.4 (1.0) | 0.5 (1.1) |
| Epiglottis | Test | not traced | 1.1 (2.4) |
| Epiglottis | Tuning | not traced | 0.5 (1.3) |

The earlier trace was wrong in two groups of positions:

- **High front vowels, /u/, and most /k/, /g/, and /d/ next to them.** It stopped near the lower edge of the jaw and left out the root down to the vallecula, 3 to 7 mm at the median below the jaw and up to 15 mm at the bottom.
- **Low back vowels (/ɑ/, /ɔ/).** It followed the epiglottis instead of the tongue root, 5 to 7 mm too far back.

The trace of /ɛ/ after /s/ also lay up to 7 mm behind the tongue at the bottom. The dorsum was not wrong and keeps its earlier trace. One setting was changed after a test frame had been seen: below the jaw the picture itself is used, because removing the jaw's shadow hid the edge in hə'tɪ (5.3 mm off, now 0.8). In /i/ the surface next to the soft palate is uncertain by up to 4.6 mm.

Lips: 32 further frames marked before retracing (`film/marks/lips.json`), half for tuning and half for testing: rounded and spread vowels, /p/ and /b/ closures, and both sentences. Distances in mm, median (90th percentile), on the test frames. The error of the most forward point is negative where the trace is too short.

| Lip | Outline, earlier | Outline, new | Most forward point, earlier | Most forward point, new |
|---|---|---|---|---|
| Upper | 0.8 (3.6) | 0.4 (1.2) | bias -1.1, size 1.1 (4.1) | bias 0.0, size 0.2 (0.7) |
| Lower | 0.7 (1.6) | 0.3 (1.0) | bias -0.4, size 0.5 (1.4) | bias 0.0, size 0.2 (0.5) |

- **What was wrong.** The upper lip was too short in every frame checked, most where it is pushed forward: 3.4 to 4.7 mm in /u/, /oʊ/, /ʃ/, and the /p/ before /ʊ/. The front of the lip is thin and dim, and the earlier trace stopped at the thicker part behind it. The lower lip was 4 to 5 mm short in /i/ of hi'di and /s/ of hə'sɛ.
- **What limits the lips.** The edge of the x-ray beam, not film grain. Brightness rises by a factor of about 2 over the 1.5 cm in front of the lips, and in /u/ of sentence 2 the upper lip reaches into it. Subtracting that slope made the edge visible there. Bright markers fixed to the film cross the lower lip and are painted out.
- **Choices made after seeing test frames.** The penalty for jumps along the contour was lowered so that the pout in /u/ of sentence 2 was followed, and the origin of the lower lip's rays was moved.

### Local thresholds in other regions
The same edge finder was run along the current outlines of the other structures, near the present edge, with settings chosen on half of the marks. Median (90th percentile) in mm on the other half:

| Structure | Present trace | With local thresholds |
|---|---|---|
| Velum, rear edge | 0.4 (1.1) | 0.4 (1.1) |
| Velum, front edge | 0.6 (1.7) | 0.6 (1.7) |
| Rear pharyngeal wall | 0.5 (1.4) | 0.6 (1.5) |
| Tongue dorsum | 0.4 (1.6) | 0.7 (1.8) |
| Tongue beside the soft palate | 0.6 (1.3) | 0.5 (1.3) |
| Tongue root | 0.7 (1.8) | 0.7 (1.7) |

None improved by more than 0.15 mm, so those traces were kept. In /i/ the largest errors beside the soft palate (up to 4.9 mm) did not change. There the picture shows two edges, one bounding a dark band and one 3 to 5 mm behind it. The nearer one may be a fold between palate and tongue. The film alone does not say which is the tongue.

### Uncertainty of each point
For the lips, each point's standard error combines the smoother's own uncertainty with the strength of the edge, scaled on the tuning frames so that about 68% of marks lie within one standard error. On the test frames 67% (upper) and 75% (lower) do, and 92% and 91% lie within two. For the tongue, velum, rear wall, and epiglottis the value is the distance that contains 68% of the marked points, separately for edges that are visible and edges that are inferred. All of this is measured against marks made by the same AI system, so errors it makes consistently are not included.

The same AI system made all the marks, with about 0.5 mm of reading error, and no person has checked them, so the traces are now as close as the marks can show.

### Where the velum is not visible
- **Upper surface**, in every frame. It is drawn as a guess between the wall and the hard palate.
- **Contact with the wall** when the port is shut. No edge is seen there, and the velum is placed on the wall because no air is seen between them.
- **Tip in low vowels** (/ɑ ʌ ʊ/). It lies against the tongue and cannot be told from it.
- **Lower surface when the tongue touches it**, as in /k/ and /g/.
- **Epiglottis in high vowels.** It stands in the airway with little contrast and is mostly inferred there.
- **Bulge near the tip.** In some frames a fainter shadow lies in front of the velum. The front edge follows the brighter one and can be 1 to 2 mm behind the fainter.

## Sound event marks
Every item and sentence was marked again with one rule per event, shared with the scene analysis work (`film/landmark_rules.py`, `film/mark_events.py`). An AI system read each event twice from the waveform and spectrogram: on whole items, and then in short windows in random order without times or names. The same rule was also computed from the sound.

| Event | Rule | Two readings, median (90% under) | Computed rule minus readings, median size |
|---|---|---|---|
| Release | First instant of the burst | 0.3 ms (0.7) | 0.5 ms |
| Voicing onset | First of three cycles that repeat | 0.6 ms (3.6) | 3.6 ms |
| Closure | Level at 0.9 to 4 kHz falls halfway | 2.5 ms (7.7) | 4.1 ms |
| Constriction (fricatives) | Noise above 3 kHz rises halfway | 1.8 ms (3.8) | 2.8 ms |

- Events carry the landmark labels of the MIT feature-cue scheme (Shattuck-Hufnagel, Choi, and others): V, G, Sc, Sr, Fc, Fr, Nc, and Nr, with `-x` for a predicted cue that is absent and `-?` for one that could not be measured. V, G, and Fr come from a rule alone and were not read individually.
- A closure mark is the middle of the fall in level (dB). `experiments/closure_rule.py` closes the lips of the simulated tract at the speeds seen in the film (6 to 16 cm/s): the mark precedes contact by 3, 7, and 14 ms (medians) with noise 35, 20, and 10 dB below the vowel. The point where 10% of the fall is left is within 4 ms of contact and moves less with noise. The table gives both. The film cannot decide between them, because traced lip contact and closure in the sound differ by more than this (last point below). The fits use the middle of the fall and were not repeated.
- The first set of marks had closures 12 ms later at the median (up to 24 ms), because it used the end of strong voicing. That lies nearer the end of the fall. It gave voicing onsets where voicing never stopped (hə'dɛ, hi'di, hi'dɑ, hi'gi, hi'gɑ), and called the start of /s/ a closure. Releases were within 2 ms.
- The same AI system made both readings, so they show repeatability, not agreement between people. No person has checked them.
- Lip contact in the picture (gap under 1.5 mm) lasts 100 to 134 ms in the five labial closures of the items, against 123 to 167 ms in the sound. At 33 ms per frame, and with the lips traced to about 0.5 mm, the picture cannot settle this difference.
