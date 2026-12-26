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
