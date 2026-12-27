# Can the model's speech be recognized?

## Blind test with new sentences

A program drew eight short sentences at random from a list of everyday words, limited to sounds the model had learned from the film. The words were locked before anyone listened. The controller had targets learned from the film for each sound, general rules for timing, pitch, loudness, and breathing, and practice against its own targets. It had no recording or film of these sentences.

| Listener | Content words right | All words right |
|---|---|---|
| One person, first listening | 11 of 29 | 23 of 52 |
| CrisperWhisper 2.0 turbo | 24 of 29 | 42 of 52 |
| PocketSphinx | 6 of 29 | 17 of 52 |
| Chance (the person's answers against the wrong sentences) | 0 of 29 | 5 of 52 |

The person found the speech almost unintelligible, although a strong recognizer found most words. So a recognizer's score on clear sound is too lenient to stand for a human listener. Stops at the ends of words were often lost or heard at another place, and /w/ was heard as /m/ or /r/ in three of four words.

## Phoneme recognizers on the film

Most items in the film are not words. Two phoneme recognizers were scored against the marked sounds, after both symbol sets were brought to one. The marks were made by an AI system and no person has checked them.

| Sound error rate | 31 items | Two sentences | Chance |
|---|---|---|---|
| pasketti-phonetic (trained on children) | 9% | 10% | 67%, 97% |
| wav2vec2-lv-60-espeak-cv-ft (adults) | 22% | 8% | 73%, 97% |

Both hear /h/ in "his", "have", and "her", which the marks leave out.

## Which part of the model costs the most

On 16 sentences, parts of the model's spectra were replaced by those of a rule-driven reference voice (flite) at the same times, and PocketSphinx counted content words out of 53. The model alone: 15. The reference's spectra with the model's timing and pitch: 29, against 34 for the reference voice as it is, so timing and pitch are not the limit. Replacing only the 35 ms on each side of the borders between sounds: 21. Replacing the middles instead: 14. Replacing voicing or loudness: 16 and 17. The movement from one sound into the next costs the most.

## Synthesizers with the same airways

`vt/maeda.py` drives Maeda's time-domain synthesizer (`vtsynth/vt_time.cpp`, unchanged) with this model's airways, lung pressure, velum, and glottal opening. Each synthesizer got one fixed filter that gives it the same average spectrum. The model's speaker constants had been fitted without VTsynth, which may favor `vt/timedomain.py`.

| | Sound errors, 16 new sentences (pasketti, adult) | Sound errors, film sentences, tongue from the picture | Content words, 16 new sentences (CrisperWhisper) |
|---|---|---|---|
| `vt/timedomain.py` | 16%, 31% | 8%, 29% | 44 of 53 |
| VTsynth, its own pulses | 28%, 62% | 37%, 53% | 31 of 53 |
| VTsynth, our three-mass folds | 38%, 62% | 34%, 64% | not run |

The posted VTsynth sound had silent gaps in /s/, /ʃ/, /h/, and the closures of /b d g/. They came from the bridge written here, which set the noise 20 times too weak for these airways and left out the sound through the walls, not from VTsynth. With both corrected (`noise` 2e-7, `wallrad`, 16 kHz), errors on the new sentences are 32% and 41% (pasketti, adult), so the adult recognizer gains much and pasketti none. The table shows the first version. Words have not been counted again.

Noise level, windpipe, radiation from the walls, sampling rate, and pulse size of VTsynth were varied. None brought pasketti's errors on the new sentences below 29%. In VTsynth, the optional term for moving walls (off by default) lowered the pressure in a closed tract that was made smaller, where it should rise, so its sign should be checked. The same effect was added to `vt/timedomain.py` (`move`), and it changed little: 21% instead of 16% on new sentences.

## SPARC

SPARC turns movements of the tongue, jaw, and lips, with pitch and loudness, into sound (Cho et al., 2024). Its voice code was taken from the film's sound.

| Input to SPARC | Sound errors, new sentences | Film sentences, tongue from the picture |
|---|---|---|
| The film's own sound, coded and rebuilt | | 8% |
| Our model's sound, coded and rebuilt | 24% | 14% |
| Our airway, velum, larynx, breathing, and pitch, through a small network | 29% | 39% |
| The same, scrambled in time | 89% | 85% |
| Our tongue, jaw, and lips alone, by linear maps | 84% | 71% |
| Tongue, jaw, and lips scrambled in time | 97% | 88% |

The small network was trained on pairs of our model's state and the channels SPARC reads from our model's sound, and each sentence was left out of its own training. SPARC does not repair wrong movements: scrambled input stays unintelligible to the recognizers. The movements that SPARC reads from the film's sound agree with the traced ones (correlation .5 to .9 per channel, map learned on one sentence and tested on the other), although it never saw the film.

### Map from the model's points to SPARC's channels

63 utterances of the model (139 s) were read by SPARC, and maps from the model's tongue points, jaw, and lips to the twelve channels were learned with each sentence left out of its own training, at every pace. Speech from the mapped movements uses the model's pitch and the loudness of its sound.

| Map | Correlation with SPARC's reading | Sound errors, 16 practice sentences (pasketti) |
|---|---|---|
| Shift, turn, and one scale per articulator | .63 | 76% |
| Linear, points only | .81 | 52% |
| Linear, points, velum, larynx, breathing, and airway | .84 | 38% |
| Small network, points only | .88 | 42% |
| Small network, points and velum | .88 | 43% |
| the same, and larynx (glottis and height) | .89 | 36% |
| the same, and breathing pressure | .90 | 32% |
| Small network, airway only | .88 | 42% |
| Small network, everything (airway added) | .90 | 30% |
| SPARC's own reading of the model's sound | | 33% |
| The same, scrambled in time | | 96% |
| Movements of another sentence | | 97% |

A linear map learned on the model alone predicts the channels that SPARC reads from the film's two sentences at .78, as well as one learned on the film's other sentence (.79). Errors of 0.5, 1, and 2 mm in the points lower the correlation of the linear map from .81 to .79, .74, and .61, and change its sound errors from 52% to 55%, 53%, and 67%. In reverse, SPARC's channels give the model's tongue points to 4.3 mm (their spread is 7.0 mm).

With velum, larynx, breathing, and airway added, the mapped movements give speech as good as SPARC's own reading of the model's sound. Points alone are enough for a usable map. What they lack is mostly the larynx and breathing (43% to 32%); the velum adds nothing here, and the airway little. The film side rests on two sentences.

The earlier linear map in the table above was learned on one film sentence only, which explains its 84%.

## Tools used, and for what

Recognizers only scored the speech; none of them produced any of it. No weights are kept in this repository.

- CrisperWhisper 2.0 turbo ([model](https://huggingface.co/nyralabs/CrisperWhisper2.0_turbo), package crisperwhisper 2.2.0), license for non-commercial research. Verbatim mode, English, no hints. Words in sentences.
- pasketti-phonetic by DrivenData ([model](https://huggingface.co/drivendata/pasketti-phonetic)), license BigCode OpenRAIL-M. Sounds.
- wav2vec2-lv-60-espeak-cv-ft by Facebook AI ([model](https://huggingface.co/facebook/wav2vec2-lv-60-espeak-cv-ft)), license Apache 2.0. Sounds, second recognizer.
- PocketSphinx 5.1.1 with its US English model ([package](https://pypi.org/project/pocketsphinx/)). First word counts and the exchange of parts.
- SPARC, Speech Articulatory Coding ([paper](https://arxiv.org/abs/2406.12998), [weights](https://huggingface.co/cheoljun95/Speech-Articulatory-Coding)), English model, license MIT. Movement to sound: this one does produce speech.
- Kokoro 82M ([model](https://huggingface.co/hexgrad/Kokoro-82M)), license Apache 2.0. A natural voice whose sound lengths are compared with the model's ([timing.md](timing.md)).
- VTsynth, S. Maeda's simulation as built by S. Ghosh, in `vtsynth/` of this repository. Comparison synthesizer.
- flite and its voice rms ([project](http://www.festvox.org/flite/)). Reference voice for the exchange of parts only.

The scripts are in `listen/`, with `film/recognizer.py`, `film/recognizer2.py`, and `film/phone_score.py`. They hold the paths of the machine they ran on.
