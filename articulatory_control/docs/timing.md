# Timing chosen by the controller

Unfinished: with this timing the sounds are harder for the recognizers, the cause is being looked for, and nobody has listened to the result.

`control/choose_time.py` plans the commands of a sentence and the length of every sound together. No sound has a length written in, and all start out at 100 ms. The plan makes one cost small:

- not being understood: for each sound, the surprise of failing to recognize it, which falls with the time during which its target is met;
- missing the target: distance from the auditory and somatosensory targets;
- effort: muscle activity and its change over time;
- time: a price per second of speech, which is lower in the last syllable of a phrase.

Muscles, jaw, lips, velum, and glottis answer their commands with their own lags, and a command may start before its sound does. Prosody enters only as precision (higher in stressed syllables of content words) and as the lower price of time at the end. The form follows Simko and Cummins (Cognitive Science, 2011), who weigh effort, parsing, and duration. Turk and Shattuck-Hufnagel ([2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC6993048)) argue that timing is specified outside the units of phonology.

There are eight weights, and the lags of the lips, velum, and glottis are assumed. The weights were chosen on 8 sentences (117 sounds) said by an open text-to-speech voice, Kokoro 82M (voices am_michael and am_fenrir).

| Lengths compared with the voice's, 8 sentences used for the fit | Correlation (log) | RMS difference (log) |
|---|---|---|
| Controller, eight weights | .71 | .54 |
| Rule table (Klatt), best pace | .47 | .68 |

On 16 sentences kept out of the fit (243 sounds):

| | Correlation (log) | RMS difference (log) |
|---|---|---|
| Controller, eight weights | .63 | .60 |
| Rule table, pace .85 | .56 | .64 |

The lead of .06 is not certain: resampling the sentences gives -.01 to .13. On all 100 sentences kept out, the rule table reaches .64, and .71 once its 29 numbers are refitted to the same voice.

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
- Follows from a weight that was put in: short weak vowels (WEAK) and a long last vowel (FINAL).
- Does not match: voiceless stops are twice as long as the voice's. Vowels before voiced sounds do not come out longer than before voiceless stops.

## Recognizers

Sound errors on the 16 practice sentences (pasketti, adult): rule table 16% and 31%, controller's timing 36% and 48%. With the rule table's glottis and velum put on the controller's movements, 26% and 51%. So about half of pasketti's loss comes from the timing of glottis and velum, and the rest from lengths or movements.

## Pace alone

The 16 practice sentences were said with the rule table at three paces. Errors of pasketti on sounds: 16%, 12%, and 18% at 1.25, 1.0, and 0.8 of the table's lengths. Content words found by CrisperWhisper: 44, 41, and 38 of 53. A faster pace alone does not make the speech clearer to the recognizers.

## What went wrong on the way

With a cost that saturates, skipping a short sound was cheaper than saying it, and sounds such as the first of "she" vanished. The surprise term above cannot be avoided that way. Hurried plans start from an unhurried one. The two parts of a diphthong each counted as a full sound, which made diphthongs too long; they now share the precision of one. The practice sentences scored above were made before that change, and the 16 sentences kept out after it.

## Tool used

Kokoro 82M ([model](https://huggingface.co/hexgrad/Kokoro-82M), Apache 2.0), package kokoro 0.9.4: a natural voice to compare lengths with. None of its sound is in the model's speech.
