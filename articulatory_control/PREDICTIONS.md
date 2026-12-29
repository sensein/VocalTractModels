# Predictions, written before the experiments were run

Written December 26, 2026, before any perturbation or film comparison was run.
All controllers drive the same plant, use the same learned forward model, and
receive auditory feedback after 100 ms and somatosensory feedback after 40 ms.

| Code | Theory | What is planned | Use of feedback |
|---|---|---|---|
| ART | Articulatory targets | One posture per phoneme, all articulators specified | Each articulator is servoed to its own target |
| TD | Gestural targets (task dynamics) | Constriction location and degree | Somatosensory state only; no audition |
| DIVA | Auditory and somatosensory target regions | Learned feedforward command | Auditory and somatosensory errors added to the feedforward command, and learned from |
| SFC | State feedback control (FACTS-like) | Constriction targets | Estimated state; audition and somatosensation correct the estimate |

## E1. Unexpected F1 shift of +25% during a sustained vowel
- ART, TD: no response.
- DIVA: opposing F1 change after the auditory delay plus articulator lag (about 130 to 180 ms), partial because the somatosensory error resists it.
- SFC: opposing change of similar latency, partial because the somatosensory signal contradicts the auditory one.
- DIVA and SFC cannot be separated by this experiment alone.

## E2. F1 shift sustained over trials, then removed
- DIVA: adaptation and an aftereffect, because feedback commands are transferred to the feedforward command.
- SFC with a fixed internal model: within-trial compensation only, no aftereffect.
- ART, TD: nothing.

## E3. Downward jaw load during the closure of /p/ and of /t/
- ART: the jaw recovers partly; no remote compensation by the upper lip; closure can fail.
- TD, SFC, DIVA: the lips compensate for /p/ and the tongue tip for /t/; the upper lip does not respond for /t/.
- Latency near the somatosensory delay plus articulator lag (40 to 90 ms).

## E4. Loss of auditory feedback after learning
- All: little immediate effect.
- DIVA without a learned feedforward command: fails.

## E5. Aerodynamics
- Labial closures sustain voicing longer than velar closures.
- With the same glottal opening gesture, voice onset is later when the constriction opens more slowly (velar later than labial).
- Raising subglottal pressure by itself moves voice onset and closure voicing without any change in articulation; no theory above contains a pressure goal, so none corrects it, except through audition.

## E6. The film (vowel contexts for /t/, and /p t k/ before two vowels)
- ART: at closure, every articulator returns to the same position whatever the vowel.
- TD, SFC: at closure, only the constricting articulator is invariant; the rest vary with the vowel.
- Auditory targets: vowels are matched in formants better than in posture across consonant contexts.
- Expected limit: unperturbed movements at 30 frames per second should not separate DIVA from SFC, since both can produce the same trajectories once learned.

## Muscle commands (written December 26, 2026, before the controllers were run with muscles)
The same four laws, sensory delays, and learned forward model, with ten muscle activations in place of the five position commands for the jaw and tongue. Lips, velum, and larynx height keep position commands.

- **M1. Film.** DIVA learns the items with muscles about as closely as with positions (within 0.05 cm), but needs more trials, because one muscle moves several coordinates.
- **M2. Unexpected F1 shift.** The response starts 20 to 40 ms later than with position commands, because activation and tissue add lag. Its direction is the same, and its size is similar at the same gains.
- **M3. Sustained shift.** The change is stored in the activations. Applied to other vowels it transfers, but less evenly than a stored change of position, because the effect of a muscle depends on posture.
- **M4. Jaw load.** With feedback off, the jaw moves less when muscles contract together. Muscle stiffness resists from the first millisecond, before any feedback could. Upper lip compensation for /p/ does not depend on it.
- **M5. Effort.** Contracting muscles together buys stiffness at a cost that rises with the square of activation. Feedback resists the load more cheaply but later.

## Facial muscles (written December 26, 2026, before the experiments below were run)
Seven facial muscles were then added for the lips and their corners (`vt/face.py`). Before this was written, learning with muscles had been tried on three film items, so M1 is not a blind prediction.

- **L1. Rounding.** The peripheral orbicularis oris is most active in /u/ and /ʊ/, and the risorius with the buccinator in /æ/ and /ɛ/, where the film shows the lips farthest back. This follows from the measured protrusion and is a check of the fit, not evidence for the model.
- **L2. Spreading.** The side view does not show the lip corners. Formants alone will not fix them: spreading by 3 mm changes the formants by less than the error of the shape-to-sound model, except perhaps in F3 or F2 of front vowels.
- **L3. Jaw load during /p/.** The marginal orbicularis oris is a ring, so a jaw pulled down also pulls the upper lip down, before any feedback (within 40 ms). The passive part is larger when the ring is active (/p/) than in an open vowel, as Gomi and colleagues (2002) found for a bilabial fricative against /a/.
- **L4. Shifted F1.** Part of the response goes to the lips. Position commands leave it out only if the lips are cheap to move in both versions, so no difference in share is expected.

## One shared set of targets per phoneme (written December 26, 2026, before the experiment was run)
Until now DIVA learned each item separately, and the muscle activations of the sentences were solved from the film. Here each phoneme gets one constant command, 17 activations in one version and articulator positions in the other. The commands and four timing constants are learned from the single items. The two sentences are then produced from them. Only the segment times of the sentences are taken from their sound. This is not a blind test in every respect: item postures had already been compared with the sentences (`film/transfer.py`), and they predicted vowels with correlations of 0.6 to 0.8 and too much jaw movement.

- **T1. Items.** One command per phoneme raises the error by less than half, compared with separate commands for each item. Items kept out of the learning come within 2 mm at the median articulator.
- **T2. Muscles against positions.** The two versions make similar errors in the items and in the sentences (within 20% of each other), because unperturbed movement does not separate them.
- **T3. Sentences.** The error is about twice that of the items. The commands themselves cause most of the extra error, not the timing: fitting new commands to the sentences removes more than half of it, and fitting new timing less than a quarter.
- **T4. Reduction.** Commands from the items open the jaw too far and move the tongue too far in the vowels of the sentences, and the more so the shorter the vowel. The slowness of the plant alone does not produce the reduction.
- **T5. Closures.** Nearly all closures are made without refitting, because the commands aim beyond the point of contact. The place of /k/ and /g/ is off where the vowel differs from those the command was learned with.
- **T6. Formants.** F1 and F2 are off by 10 to 15% in the sentences, against 2 to 4% for paths fitted to the film.

## Deformable tongue (written December 27, 2026)
No predictions were written before the deformable tongue (`vt/hydrostat.py`) was first fitted to the film, so none of those fits is a test. The front and back parts of the inner muscles were separated after looking at nine frames. The force scale, the rest shape, and the effort cost were then changed because the first activations looked implausible (up to 100% for the inner muscles). The force scale and the stiffness come from the literature, not from the film.

The following was written before the shared targets were run with the final settings. One run with the first settings on all items had been seen (1.9 mm for learned items, 1.5 mm with separate commands for each item).

- **D1. Items left out.** One set of activations per phoneme brings the surface of items kept out of the learning within 2.5 mm on average, worse than the learned ones by less than a third.
- **D2. Sentences.** The richer mechanics do not repair the sentences. The error stays above 2.5 mm, and fitting new commands removes more of it than fitting new timing.
- **D3. Muscle recordings.** With an effort cost, the genioglossus (posterior) is highest in /i/ and /u/, the hyoglossus in /ɑ/, and the styloglossus is low in front vowels, as Alfonso, Honda, and Baer (1983) recorded. The superior longitudinal and mylohyoid may disagree, because the contour constrains them least.
- **D4. Sliding of /k/ and /g/.** With a constant command during the closure, the tongue body slides forward along the palate, as in Perrier, Payan, Zandipour, and Perkell (2003). In the film the sliding depends on the vowels before and after.

## Target regions, reduction, and loads with the deformable tongue (written December 27, 2026, before any of these runs)
One constant command per phoneme failed in the sentences (D2). That does not speak against targets in DIVA, where a target is a region in auditory and somatosensory space and the commands follow from the region and the posture before it (Guenther, 1995). Here each phoneme gets a region learned from the single items: the range that its tokens cover in formants, in place and degree of the constrictions, and in contact. Commands are then the smallest change from the command before that brings the tongue into the region. The weights of the search are set beforehand and not fitted to the sentences. The same segments, timing scheme, and measure of distance are used as for the constant commands (sentences 3.1 and 3.8 mm, commands refitted to the sentences 2.3 and 2.6 mm).

- **S1. Sound.** With the airway taken from the mesh, and its constants set on the vowels of the items, vowels kept out come within 4, 6, and 10% (F1, F2, F3) at the median. The sentences, which set nothing, are off by up to half as much again.
- **R1. Items left out.** Regions do no better than constant commands (2.0 mm), within 15%.
- **R2. Sentences.** Regions lower the error by 10 to 25% against constant commands, and do not reach the commands refitted to the sentences.
- **R3. Kind of target.** Regions in formants alone give the formants as well as constrictions and contact do, but the tongue contour is worse, because several shapes give the same formants.
- **R4. Region against point.** The middle of each region as a point target does worse than the region in the sentences, by at least 5%.
- **R5. Looking ahead.** Commands planned for the whole sentence at once, with the smallest total change, are closer to the film than commands that only follow from the past, mainly in /k/ and /g/, whose place depends on the next vowel.
- **R6. Reduction.** If the cost of missing a region grows with the time spent in the sound, short vowels are reached only in part. This lowers the error in the vowels of the sentences by at least 10%, most in the shortest ones.
- **P1. Pressure on the palate.** Closures need targets beyond the palate. With them, the closures of /t/ and /k/ hold when the jaw is pulled down by 1 N. With commands that only just touch the palate, they open.
- **P2. Jaw load in vowels.** The jaw carries the tongue with it, but the tongue surface under the palate moves less than the jaw. DIVA brings back part of the constriction after its somatosensory delay.
- **P3. Shifted F1.** The response has about the same size and delay as with the rigid tongue (about 20% of the shift after 0.9 s), because it is set by the gains and the delay.

## Choice of a posture inside a region (written December 27, 2026, before any of these runs)
Seen before this was written: the error of all earlier versions split into sounds with and without a region (`film/region_coverage.py`). Sounds that the items do not have hold 12% of the frames of sentence 1 with errors of 7 to 9 mm, and 41% of sentence 2 with errors near 4.3 mm. In covered sounds the fixed commands are off by 2.4 and 3.3 mm, the regions by 2.8 and 3.3 mm, and the best path inside the regions by 1.5 and 2.1 mm. The claims below are about covered sounds.

Three forms of preference, each with few fitted values. The values are learned from the items and tested on the sentences, then learned on one sentence and tested on the other.
- *Stored command.* The command starts from the one learned for the sound, as in DIVA's feedforward part, and is changed only as far as the region asks. Two values: the pull of the stored command and that of the command before. The stored commands are learned from the items with a cost of effort (256 numbers).
- *Habitual posture.* A pull toward one posture of this speaker, the mean of the stored commands. Two values.
- *Cost of moving.* Jaw and hyoid, muscles from outside the tongue, and muscles inside it differ in how much a change costs. Three values.

- **C1.** The stored command is the best of the three. It beats plain regions by 5 to 15% in the sentences, and fixed commands by less than 10%.
- **C2.** The habitual posture helps the items and the sentences by less than 5%.
- **C3.** Unequal costs help the items by at least 5%, but most of that is lost in the sentences.
- **C4.** No form closes half of the gap between plain regions and the best path inside the regions.
- **C5.** Values learned from one sentence keep at least half of their gain on the other.
