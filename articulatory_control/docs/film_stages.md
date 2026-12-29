# Pitch, intensity, and movement: the film's sound against the model

The question is where the model loses something. The film is the evidence for Ken's movement, and his sound is the evidence for sound. SPARC's twelve channels are not a measurement of Ken: they are the movements of the one speaker it learned from (MNGU0), predicted by a linear map from speech features that use context (Cho et al., arXiv 2406.12998). The correlations below compare two readings by SPARC, or the film with a reading by SPARC, and are used for timing and for sound against sound. An AI system traced the film and ran this comparison, and no person has checked the traces. The analysis covers the film's two sentences and, for the traced contours, its 31 items. Two sentences are little material.

**Decision (December 28, project lead):** SPARC is no longer run on the model's sound, because that is a fit of a fit. Results below that rest on it ("heard in the model's sound") are kept as a record and should not be used for conclusions. From here on, SPARC's reading of Ken's sound is compared with the fits to the film, with single film frames as the check, by correlation, lag, speed, and the times of closures. The model's sound is compared directly with Ken's sound (`docs/voice.md`).

Stages: (1) the tongue contour of single frames with the jaw and lips, (2) the model's tongue fitted to the picture, (3) SPARC's reading of the sound that the model makes with those movements. One affine map per moment, without lags or context, turns (1) and (2) into SPARC's twelve channels. It is learned on pieces other than the one it is tested on.

**Copied from the film's sound in the model:** the pitch, where the voice is on, the borders of the sounds and with them the times of closure, and the lung pressure from vowel to vowel. Agreement there shows only that the model can follow. The movements of the version used here (`picown`) come from the picture.

## Results

| | Sentence 1 | Sentence 2 |
|---|---|---|
| Pitch: correlation, median error (semitones), copied | .99, .17 | 1.00, .13 |
| Intensity: correlation, median error (dB), partly copied | .84, 2.4 | .87, 1.4 |

- Closures of /p t k/ are too silent: 40 dB below the loudest parts, against 25 dB for Ken. Part of Ken's level may be room noise.
- Single faults in voiced closures: /b/ in "blood" loses its voice (39 dB down, Ken 19), and /g/ in "soggy" closes too little (14 dB down, Ken 22).
- The intensity falls 8 ms later than Ken's at closures (median, half within -4 to 12 ms). /s/ after "Ken" starts 41 ms late. Releases (-1 ms) and voice onsets (2 ms) agree.

| Movement, correlation with the reference | Tongue back | Blade | Tip | Jaw | Upper lip | Lower lip | All |
|---|---|---|---|---|---|---|---|
| Traced, single frames | .79 | .80 | .81 | .86 | .73 | .89 | .81 |
| Fitted by the model | .80 | .81 | .84 | .89 | .75 | .90 | .83 |
| Heard in the model's sound | .82 | .81 | .80 | .93 | .80 | .90 | .84 |

- **Correction (December 28).** An earlier version of this page said that traced and fitted tongue movements have half the size of SPARC's between 3 and 6 Hz, and that SPARC takes part of the fast movement from the sound. That was wrong. The affine map made the lines smooth, because a map between two mouths shrinks whatever it cannot predict. Sizes in SPARC's units and in the film's centimeters are not comparable. Measures that need no map show no loss in the trace, and little in the fit (next section).
- The fast parts agree little in detail. The coherence above 6 Hz is .1 to .3 at every stage.
- Lags between articulators are small. In the trace the tongue back leads the other parts by 11 ms (standard error 5). In the model's sound the blade is 11 ms late (5) and the lower lip 12 ms early (7). A lag shared by all parts cannot be separated from the drift between sound and picture.

One part at a time exchanged in SPARC's code of Ken's sentences, with his voice code. Sound errors of two recognizers (pasketti, adult), 59 sounds:

| Version | Errors |
|---|---|
| Ken's sound itself | 7%, 8% |
| All Ken's, rebuilt | 8%, 12% |
| Only the pitch from the model | 8%, 14% |
| Only the intensity from the model | 12%, 17% |
| Only the movements from the model's sound | 15%, 37% |
| All three from the model | 24%, 27% |
| The model's sound itself | 10%, 27% |
| Traced movements through the map | 46%, 49% |
| Fitted movements through the map | 49%, 58% |

In these swaps the movements cost the most. By ear all versions can be followed, and the model's own sound is the worst, because of its voice (`docs/voice.md`). A linear map per moment, whose reading correlates at .8, is not enough for speech.

Code: `listen/film_stages.py`, `listen/film_pitch_intensity.py`, `listen/film_figures.py`, `listen/film_stages_data.py`, `listen/sparc_swap_film.py`.

## Without smoothing

The film's two sentences were traced frame by frame without the smoother over time, and the tongue model was fitted to those frames without a penalty on changes of its commands (one set of commands every 10 ms instead of 30). Muscles and tissue keep their own lag. A second version puts the surface of each frame directly into the airway, joined by straight lines between frames. The tracing of a frame still takes the neighboring frames as part of its evidence.

| | Smoothed fit | Fit without smoothing | Single frames, no fit | Ken |
|---|---|---|---|---|
| Sound errors (pasketti, adult), 59 sounds | 10%, 27% | 8%, 20% | 14%, 22% | 7%, 8% |
| Closing and opening of the tongue, 20 to 80% (21 movements) | 63 ms | 62 ms | 50 ms | (SPARC's reading of his sound: 49 ms) |
| The same, heard by SPARC in the sound | 50 ms | 52 ms | 53 ms | 49 ms |

- /g/ in "soggy": the tongue back rises by about 1.5 cm in about 100 ms in single frames, in the smoothed trace, and in both fits.
- Jitter of single frames in still stretches: 0.1 to 0.3 mm along most of the tongue, up to about 1 mm in the front-to-back place of the tip.
- A listener who knows the sentences hears the two fits as roughly similar.
- **The closure times come from the film's sound.** With closures from the picture alone the errors rise to 29% and 68%. One frame every 33 ms is probably too coarse for them.
- In both fits the tongue body is about 4 mm too high in the first /d/ of "did". Elsewhere the fits follow the film to about 1 mm.

Code: `listen/film_rough.py`, `listen/film_rough_measures.py`, `listen/film_smoothness.py`, `listen/tract_views.py`.

## A measuring fault in the earlier sounds

For the synthetic voice and the masked network, loudness was measured over 40 ms and given to SPARC 10 ms early. SPARC measures it over 20 ms. This softened rises of the level (98th percentile in the upper bands: 7.6 dB in 10 ms with SPARC's own values, 6.7 with ours, 8.8 in the recording). `masked/data.py` now measures it as SPARC does.
