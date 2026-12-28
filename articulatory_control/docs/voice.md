# The model's voice against Ken's

A listener who knows the sentences finds the model's own sound the worst of six versions of the two film sentences, because of the voice itself. It sounds more nasal than Ken and like an old recording. The movements are held fixed here (tongue fitted to the picture alone), and only the synthesizer changes. No person has checked the measurements. **State on December 28, 2026:** the causes are found, nothing is repaired yet, and the filter is still in `film/say.py` (`BAND`, `EQ`) and `control/speak.py` (`OUT`, `EQ2`).

## What was found

1. **The output filter.** `film/say.py` passed the model's sound through a low-pass filter at 3 kHz and a fixed equalizer. They were chosen to match the film's average spectrum, on the assumption that the recording has a limited band. The film's sound track reaches about 12 kHz in /s/, so that assumption was wrong. The filter hid other faults: without it the earlier voice is 24 dB too strong at 4.5 to 6 kHz in vowels and 28 dB in /s/, because the noise sources were set too strong.
2. **First and second formant.** F1 is about 90 Hz too high and F2 about 5% too low in the median vowel. The width of the airway cannot be seen from the side.
3. **The source.** The first harmonic is 9 to 10 dB too strong against the second (Ken: about 0 dB).
4. **The nose.** Shutting the port changes vowels by less than 1 dB in every band, and does not repair the measures that mark a nasal vowel. It is almost shut in most vowels already. /n/ itself is 3 to 10 dB too strong at 0.5 to 2 kHz.

| Vowels, dB by band minus Ken | 80-250 | 250-500 | 500-1000 | 1-2 kHz | 2-3 kHz | 3-4.5 kHz | 4.5-6 kHz | 6-7.8 kHz |
|---|---|---|---|---|---|---|---|---|
| Earlier voice, no filter | 1 | -2 | 1 | 0 | -1 | 8 | 24 | 17 |
| The same, port shut | 1 | -2 | 1 | 0 | 0 | 8 | 24 | 17 |
| The same, with the filter | 2 | -1 | 0 | 2 | 2 | 5 | 6 | -13 |
| New voice settings, no filter | 2 | -2 | 2 | -1 | -4 | -1 | 14 | 7 |

## Source against airway

Both sounds were split frame by frame into a source and a filter (linear prediction, order 18, after a first-order tilt), and the parts were exchanged. Leftover formants stay in the source, and the spectrum of noise counts as filter, so the split is not clean.

| | Sound errors (pasketti, adult) | Cochleagram distance (dB) |
|---|---|---|
| Ken, split and joined | 7%, 8% | 0.2 |
| Our source, Ken's filter | 8%, 14% | 2.9 |
| Ken's source, our filter | 10%, 24% | 3.8 |
| Ours | 10%, 37% | 4.7 |

The filter side costs more for the recognizers. The source sets the strong first harmonic.

## Constants fitted to Ken's sound (unfinished)

`listen/fit_voice.py` fits 26 constants (folds, lung pressure, noise, walls, losses, nose, and the hidden width of the airway by region) with the movements held fixed and no filter at the output. It learns on one sentence, to be tested on the other. It was stopped after 6 and 7 of 26 rounds. The weighted distance had fallen from 1.69 to 1.44 (learned on sentence 1) and from 1.73 to 1.37 (sentence 2), and the test on the other sentence was not run. Both searches moved the same way in the airway: a wider throat (about 20%) and a narrower mouth (20% to 35%), which lowers F1 and raises F2. Values: `results/voice_fit_unfinished.json`. Nobody has heard this version, and the setting is not in use.

The measures in the fit were chosen by one check: they should rank the model's own sound worst of the six versions, as the listener did. Cochleagram, level by band in vowels, /s/, and voiced closures, H1-H2, A1-P1, A1-A3, A1-A4, F1, and B1 do. Roughness of the upper bands, cepstral prominence, A1-P0, and level in /n/ do not. Six files and one listener are little evidence.

Code: `listen/voice_parts.py`, `listen/voice_metrics.py`, `listen/voice_distance.py`, `listen/source_swap.py`, `listen/fit_voice.py`.
