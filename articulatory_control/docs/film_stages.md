# Pitch, intensity, and movement: the film's sound against the model

SPARC's reading of Ken's own sound is the reference, because SPARC rebuilds that sound well (a listener's judgment). The question is where the model loses something. An AI system traced the film and ran this comparison, and no person has checked the traces. The analysis covers the film's two sentences and, for the traced contours, its 31 items. Two sentences are little material.

Stages: (1) the tongue contour of single frames with the jaw and lips, (2) the model's tongue fitted to the picture, (3) SPARC's reading of the sound that the model makes with those movements. One affine map per moment, without lags or context, turns (1) and (2) into SPARC's twelve channels. It is learned on pieces other than the one it is tested on.

**Copied from the film's sound in the model:** the pitch, where the voice is on, the borders of the sounds and with them the times of closure, and the lung pressure from vowel to vowel. Agreement there shows only that the model can follow. The movements of the version used here (`picown`) come from the picture.

## Results

| | Sentence 1 | Sentence 2 |
|---|---|---|
| Pitch: correlation, median error (semitones), copied | .99, .17 | 1.00, .13 |
| Intensity: correlation, median error (dB), partly copied | .84, 2.4 | .87, 1.4 |

- Closures of /p t k/ are too silent: 40 dB below the loudest parts, against 25 dB for Ken. Part of Ken's level is noise of the old recording.
- Single faults in voiced closures: /b/ in "blood" loses its voice (39 dB down, Ken 19), and /g/ in "soggy" closes too little (14 dB down, Ken 22).
- The intensity falls 8 ms later than Ken's at closures (median, half within -4 to 12 ms). /s/ after "Ken" starts 41 ms late. Releases (-1 ms) and voice onsets (2 ms) agree.

| Movement, correlation with the reference | Tongue back | Blade | Tip | Jaw | Upper lip | Lower lip | All |
|---|---|---|---|---|---|---|---|
| Traced, single frames | .79 | .80 | .81 | .86 | .73 | .89 | .81 |
| Fitted by the model | .80 | .81 | .84 | .89 | .75 | .90 | .83 |
| Heard in the model's sound | .82 | .81 | .80 | .93 | .80 | .90 | .84 |

- The fit does not lose movement that the trace has. Size of the movement between 3 and 6 Hz: traced .5 to .6 of the reference for the tongue and .7 to .9 for jaw and lips, fitted the same. From 6 to 12 Hz both have about .4.
- Heard in the model's sound, the movements have full size again (.9 to 1.2), though the movements that made the sound were slow. SPARC reads fast movement from fast changes of the sound. Its reading is therefore not a pure measure of how fast the articulators moved.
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

The movements cost the most. A linear map per moment, whose reading correlates at .8, is not enough for speech.

Code: `listen/film_stages.py`, `listen/film_pitch_intensity.py`, `listen/film_figures.py`, `listen/film_stages_data.py`, `listen/sparc_swap_film.py`.

## A measuring fault in the earlier sounds

For the synthetic voice and the masked network, loudness was measured over 40 ms and given to SPARC 10 ms early. SPARC measures it over 20 ms. This softened rises of the level (98th percentile in the upper bands: 7.6 dB in 10 ms with SPARC's own values, 6.7 with ours, 8.8 in the recording). `masked/data.py` now measures it as SPARC does.
