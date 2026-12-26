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
