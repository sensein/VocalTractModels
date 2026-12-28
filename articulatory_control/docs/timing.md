# Timing chosen by the controller

State on December 27, 2026: the controller chooses its own timing, but the rule table is still closer to natural lengths and easier for the recognizers. A listener who knew the words could recognize much in all versions, but found them unnatural and sluggish, the one with the natural voice's lengths too.

`control/choose_time.py` plans the commands of a sentence and the length of every sound together. No sound has a length written in, and all start out at 100 ms. The plan makes one cost small:

- not being understood: for each sound, the surprise of failing to recognize it, which falls with the time during which its target is met;
- missing the target: distance from the auditory and somatosensory targets;
- effort: muscle activity and its change over time;
- time: a price per second of speech, which is lower in the last syllable of a phrase.

Muscles, jaw, lips, velum, and glottis answer their commands with their own lags, and a command may start before its sound does. Prosody enters only as precision (higher in stressed syllables of content words) and as the lower price of time at the end. The form follows Simko and Cummins (Cognitive Science, 2011), who weigh effort, parsing, and duration. Turk and Shattuck-Hufnagel ([2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC6993048)) argue that timing is specified outside the units of phonology.

There are eight weights, and the lags of the lips, velum, and glottis are assumed. The weights were chosen on 8 sentences (117 sounds) said by an open text-to-speech voice, Kokoro 82M (voices am_michael and am_fenrir).

Correction, 4:45 PM: an earlier version of this page gave the controller a lead over the rule table (.71 against .47, and .63 against .56). That was an error. The voice's own list of lengths counts the pause after the last sound (about 300 ms) as part of that sound, and leaves about 40 ms out of the first one. With both corrected from the 92 sentences whose sound was kept (`listen/timing_corrected.py`), the controller has no lead:

| Lengths compared with the voice's | Correlation (log) | RMS difference (log) |
|---|---|---|
| Controller, 8 sentences used for the fit (117 sounds) | .54 | .54 |
| Rule table, pace .85, same sentences | .55 | .53 |
| Controller, 16 sentences kept out (243 sounds) | .49 | .58 |
| Rule table, pace .85, same sentences | .59 | .54 |
| Controller, kept out, without first and last sounds (211) | .57 | .55 |
| Rule table, pace .85, same sounds | .62 | .54 |

On the sentences kept out the controller is behind by .10 (.04 to .16 when the sentences are resampled). Its weights had been fitted to the uncorrected lengths.

A new fit on corrected lengths (12 sentences, 9 settings tried, `listen/timing_refit.py`) changed little: .50 and .53 on its own sentences. On 16 more sentences not used before (244 sounds, `listen/timing_held_out_2.py`):

| | Correlation (log) | RMS difference (log) |
|---|---|---|
| Controller, new weights | .49 | .54 |
| Rule table, pace .85 | .59 | .53 |

The controller is again behind, by .11 (.02 to .20). Two of its 244 sounds were shorter than 25 ms. So the costs as written here do not yet explain natural lengths as well as the rule table does.

Median lengths in the same 16 sentences, in ms (the voice's lengths come in steps of 25 ms):

| Kind of sound | Count | Voice | Controller | Rule table |
|---|---|---|---|---|
| Strong low vowel | 9 | 125 | 96 | 153 |
| Strong high vowel | 11 | 100 | 74 | 109 |
| Weak vowel | 43 | 50 | 55 | 93 |
| Last vowel | 16 | 225 | 190 | 175 |
| Voiceless stop | 32 | 50 | 97 | 84 |
| Voiced stop | 19 | 100 | 84 | 54 |
| Voiceless fricative | 17 | 100 | 84 | 97 |

- Appears without being written in: low vowels longer than high ones.
- Follows from a weight that was put in: short weak vowels (WEAK) and a long last vowel (FINAL). Where a sentence ends in a vowel, the voice's length in this table still includes the pause.
- Does not match: voiceless stops are twice as long as the voice's. Strong vowels are about 10% short.
- Cannot be judged here: longer vowels before voiced sounds. In these 16 sentences the voice does not show it either (100 ms before voiced sounds, 125 ms before voiceless stops), since the vowels differ.

## Recognizers

Sound errors on the 16 practice sentences (pasketti, adult): rule table 16% and 31%, controller's timing 36% and 48%. With the rule table's glottis and velum put on the controller's movements, 26% and 51%. With the controller's lengths and the older planner's movements, 28% and 53%. So the lengths themselves account for more than half of pasketti's loss, and the controller's glottis and velum for the rest.

The voice's own lengths were tried too, on the older planner's movements and scaled to the controller's length for each sentence: 26% and 40%. The rule table at about the same overall pace gives 12% to 18% and 32% to 35%. So natural lengths alone do not make this model clearer. In natural speech weak syllables pass in 50 to 100 ms, and the model's movements do not reach their targets in that time. The movements between sounds have to improve along with the lengths.

With the new weights the controller speaks at 5.3 syllables per second, slightly faster than the voice (4.9 without its pauses). Sound errors are 28% and 49%, and CrisperWhisper finds 25 of 53 content words (rule table: 44, 41, and 38 at its three paces). The controller's timing makes the model harder to understand for the recognizers.

Sixteen practice sentences, all versions:

| Timing | Seconds per sentence | Sound errors (pasketti, adult) | Content words found by CrisperWhisper, of 53 |
|---|---|---|---|
| Rule table, first pace | 2.2 | 16%, 31% | 44 |
| Rule table, 20% faster | 1.8 | 12%, 32% | 41 |
| Rule table, 36% faster | 1.4 | 18%, 35% | 38 |
| Natural voice's lengths, older movements | 1.6 | 26%, 40% | 29 |
| Controller, new weights | 1.2 | 28%, 49% | 25 |
| Controller, new weights, time cost 18 instead of 40 | 1.7 | 30%, 43% | 34 |

## Movements

In the 16 practice sentences, some weak vowels miss their targets by more than strong ones (/i/, /u/, /ɑ/), others do not (/ɪ/). Shorter vowels do not miss by more in general (r = .15 between length and miss, within vowels, in the wrong direction). Undershoot that grows with pace has therefore not been shown.

## Pace alone

The 16 practice sentences were said with the rule table at three paces. Errors of pasketti on sounds: 16%, 12%, and 18% at 1.25, 1.0, and 0.8 of the table's lengths. Content words found by CrisperWhisper: 44, 41, and 38 of 53. A faster pace alone does not make the speech clearer to the recognizers.

## What went wrong on the way

With a cost that saturates, skipping a short sound was cheaper than saying it, and sounds such as the first of "she" vanished. The surprise term above cannot be avoided that way. Hurried plans start from an unhurried one. The two parts of a diphthong each counted as a full sound, which made diphthongs too long; they now share the precision of one. The practice sentences scored above were made before that change, and the 16 sentences kept out after it.

## Tool used

Kokoro 82M ([model](https://huggingface.co/hexgrad/Kokoro-82M), Apache 2.0), package kokoro 0.9.4: a natural voice to compare lengths with. None of its sound is in the model's speech.

## Lengths as a joint pattern

A proposal from the listener: timing follows from a joint distribution over phonotactic context, gated by an overall gain. A first check on the natural voice's lengths (first and last sounds left out; learned on 120 sentences and tested on 100, only on words that were not in the training part; `listen/timing_context_new_words.py`):

| Length predicted from | Variance explained |
|---|---|
| The sound alone | 39% |
| and its neighbors | 54% |
| and stress, place in the word, and last word | 75% |
| and joint combinations of these | 73% |

Context carries about as much as the sound itself. When the words are known from training, joint combinations bring it to 90%, so part of the pattern belongs to particular words. Limits: the voice is itself a network that sets lengths from context, so part of this is built in, and it speaks at one pace, so the gain cannot be tested with it. Recordings of people at several paces are needed for both.

Lengths are not all of it, since the version with the voice's own lengths already carries this pattern. On average, the model's spectrum also changes as fast as the voice's (1.17 and 1.15 dB per ms), with faster peaks (2.4 and 2.0). So the sluggishness does not come from slow change overall. When each movement starts and how far it overlaps with its neighbors may belong to the joint pattern as well; this has not been tested.

### In people

The TIMIT sample in NLTK (16 talkers, 160 utterances, 5,151 sounds, marked by hand; non-commercial license) was used to test both parts (`listen/people_lengths.py`, `listen/people_gain.py`).

- Context: in talkers left out, the sound alone explains 43% of the variance of log length, and the sound with its neighbors, place in the word, and phrase end 57%. Stress is not marked in the sample. After that, neighboring sounds have nothing left in common (r = -.02).
- Shared pattern: when all 16 talkers read the same two sentences, one shared pattern explains 83% and 85% of the variation in word lengths.
- Gain: overall pace differs by 9% between talkers. One gain per talker explains a quarter of the differences that remain.
- The gain does not act evenly. Words without content ("in", "me", "to") stretch about twice as much as pace alone, and content words less.

## Movements against a natural voice (in progress)

SPARC read the same 16 sentences from two natural voices (Kokoro) and from the model, and the movements were lined up sound by sound (`listen/move_natural.py`). The two voices agree at a correlation of .92 over twelve channels, and the model agrees with them at .74. Its front-to-back tongue movements are about a quarter too small and a fifth too slow, their height is about right, and jaw and lips come 10 to 20 ms late.

A network (`listen/joint_pattern.py`) learned lengths, movements, pitch, and loudness together from 220 random sentences of the voice. On the 16 practice sentences, which it had not seen (most of their words it had):

| | Correlation with the voice | The other natural voice |
|---|---|---|
| Lengths, without first and last sounds | .94 | |
| Movements, twelve channels | .91 | .93 |
| Pitch | .77 | .72 |
| Loudness | .77 | .81 |

One gain sets the pace; words without content take 1.7 times the change.

`control/joint.py` lets the controller take the movements as a goal beside Ken's targets, either through a linear map from the model's points or through a network that predicts what the model will hear from its whole state (`listen/hear_itself.py`, .91 on sentences left out). The model then hears itself and corrects its aim (`listen/say_joint.py`). It expects to reach the goal (.80 to .94) but is heard to reach it only at .70 to .72. Against the natural voices' own reading it stays at .76, the same as with the rule table. With one voice's exact movements as the goal it reaches .82. So the pattern can be learned, and the model of the mouth and its sound does not yet carry it.

Pitch: the rule moved over 5 semitones within a sentence, against 9 and 14 in the two voices and 10 in the film. With learned pitch the model reaches about 7.

Four practice sentences (12 content words, too few for firm conclusions):

| Version | Sound errors (pasketti, adult) | Content words of 12 |
|---|---|---|
| Rule table, 20% faster | 11%, 25% | 10 |
| The same with learned pitch | 8%, 30% | 10 |
| Joint pattern in the model: lengths, movements, pitch | 19%, 38% | 8 |

The learned pattern played straight through SPARC in Ken's voice, without the model, gives 33% and 62% and 24 of 53 content words on all 16 sentences. A listener found the pattern through SPARC natural in texture but like a drunk speaker, and the three versions from the model alike, distorted, and like a robotic vocoder.

## Texture and pace (December 27, evening)

A listener called the model of the mouth distorted and like a robotic vocoder, and the learned pattern through SPARC natural in texture but like a drunk speaker. Two checks followed, on four practice sentences. An AI system ran them, and a person has not yet judged the new sounds.

**Texture.** `listen/texture.py` measures recordings and the model in the same way. People: 8 men of the TIMIT sample in NLTK. Medians within a sentence, then averaged.

| | 8 men | Film | SPARC | Model before | Model, new settings |
|---|---|---|---|---|---|
| Change of period from cycle to cycle, % | .75 | .78 | 1.15 | .69 | .82 |
| Change of strength from cycle to cycle, % | 2.6 | 2.0 | 2.7 | 1.0 | 3.1 |
| Likeness of neighboring cycles, 2.5 to 4.5 kHz | .77 | .70 | .60 | .35 | .53 |
| First harmonic above the second, dB | -6.5 | -.2 | .5 | 9.0 | 3.2 |
| Fall of the level between pulses, 80 to 1000 Hz, dB | 14.5 | 15.8 | 16.7 | 26.8 | 21.9 |

So the model was too noisy between 2.5 and 4.5 kHz, too even in strength, too strong in its first harmonic, and its level fell too far between pulses. Variation of the period was about right already, and firing motor units (`vary`) changed little. The filter at 4.5 kHz was not a cause: without it the model is much brighter than people. Lower wall, friction, or contact losses did not change the fall between pulses, which is still unexplained in part.

New settings (`listen/texture_versions.py`): breath noise a third of the former, lung pressure .7 times, thyroarytenoid .4 instead of .2, lateral cricoarytenoid .65 instead of .6, firing motor units on, and uneven pressure under the folds (`puff`, 3%, assumed). Afterward a filter lowers the first harmonic by 7 dB, and a weak room tail (.2 s, 10 dB below the direct sound, assumed) is added. The last two describe a recording and not a speaker. They repair the numbers, not the cause. Sound errors are about the same (10% and 30%, against 8% and 22%).

**Pace and size.** The movements that SPARC reads from a natural voice were played by SPARC with Ken's speaker code.

| Played by SPARC in Ken's voice | Sound errors (pasketti, adult) |
|---|---|
| First natural voice's own movements, pitch, and loudness | 6%, 14% |
| Second natural voice's | 10%, 17% |
| First voice's, slowed to the pace of the learned pattern | 14%, 30% |
| Learned pattern | 25%, 43% |
| Learned pattern at the natural pace | 21%, 67% |
| Learned pattern at the natural pace and size | 25%, 38% |

SPARC is therefore not the cause. The learned pattern takes about 1.4 times as long as the voice, its movements are about a fifth smaller, and they run at 31 to 44 units per second against 55 to 69. Slowing the natural movements costs half of the difference in errors. The rest is in the pattern itself, as expected from a squared error that averages over versions.

## Masked prediction, small version (December 27, late evening)

Code in `masked/`. One network (2.4 million parameters) learned from 1,045 random sentences, 29 minutes, by two synthetic voices (Kokoro), about 25 minutes on two processor cores for each loss. It sees the plan, SPARC's twelve channels with pitch and loudness, and a cochleagram, and predicts the parts that are hidden. A second, smaller network does the same for the lengths. Tested on the 16 practice sentences in one of the voices. None of these sentences was in the training, but 91 of their 95 words were, and 60 of 79 pairs of neighboring words.

| From the plan alone, against the voice | Squared error | Flow matching | Earlier joint pattern |
|---|---|---|---|
| Movement, correlation | .98 | .94 | .91 |
| Movement, size | .98 | 1.00 | .84 |
| Movement, speed | 1.02 | 1.05 | |
| Pitch, correlation | .89 | .82 | .77 |
| Hearing, changes slower than 10 ms, correlation and size | .97, .98 | .92, .98 | |
| Hearing, changes within 10 ms, correlation and size | .31, .39 | .11, .73 | |
| Sound errors through SPARC in Ken's voice, own lengths (pasketti, adult) | 10%, 16% | 20%, 31% | 33%, 62% |

The voice's own movements, played in the same way, give 10% and 16%. The earlier pattern was spoken 1.4 times slower and tested the same sentences.

Other directions: hearing from movement .96 (squared error) and .88 (flow), movement from hearing .95 and .85, both without the plan. Lengths: one drawn version .94, the average of 24 .96, with the voice's full spread.

What this shows, and what it does not:

- The slow and small movements of the earlier pattern are gone. The squared error did not blur the movements here, contrary to the expectation in issue 17. A synthetic voice says a sound in nearly the same way each time, so there is little to average. Recordings of people vary more, and the comparison has to be made again there.
- For the fine structure of hearing (single pulses, bursts), the squared error does blur: .39 of the voice's size, against .73 with flow matching. This is where texture sits.
- Most of the slow pace of the earlier pattern was a setting and not learned: it was spoken with a gain of 1.2 (1.36 for words without content), to come nearer to the film's pace.
- The gain over the earlier pattern has several possible sources: five times the data, whole sentences instead of two neighbors, and hearing beside movement. They were not separated.
- Recognizers and measurements only. A person has not yet judged the sounds.

Tool: PyTorch, for the networks.
