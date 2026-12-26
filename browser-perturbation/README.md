# Auditory perturbation of speech in a web browser

A page that shifts F1, F2, and pitch of a person's own voice in real time, runs perturbation experiments, and exports recordings for comparison with simulated perturbations of a control model. Sound is processed and stored in the browser; nothing is uploaded.

**State, December 26, 2026.** Tested with synthetic voices, recorded voices, and simulated speakers, and in Chromium through `check.html`. A first run with a microphone and headphones gave a stable round trip of 32.3 ms. A first session with a person, recorded with an earlier version, led to the rules on level, noise, and holding time below. A response of a person has not been shown yet.

## Start

The page is served at https://sensein.group/VocalTractModels/ from the branch `gh-pages`, which holds only the files that the page needs. `sh publish.sh` updates that branch. The page `check.html` beside it runs the audio code on a synthetic voice in the browser at hand and reports whether the shifts come out as set. `index.html?simulate` runs the page with a simulated speaker, without a microphone. To run it on your own computer instead:

```
python3 serve.py
```

This serves the page on this computer only and opens it. A browser gives a page the microphone only over https or from localhost. Use wired closed headphones and a wired or built-in microphone.

1. **Setup**: start audio, check the microphone level, set the level of the page and then the system volume, and measure delay and gain last. The output starts low and has a limiter.
2. **Design**: within-trial shifts at random onsets, or sustained shifts with baseline, ramp, hold, and washout. Noise probes and masking noise in all trials are optional.
3. **Voice**: two seconds of silence and eight seconds of the task words set the thresholds, the pitch range, and the formant tracker.
4. **Run**: the session. For held sounds a bar starts with the voice and shows how long to hold. Mute or Esc silences everything and pauses.
5. **Results**: usable trials, the response with 95% confidence intervals, and the download, with or without sound.
6. **Listen**: try the shifts. Not for participants before a session.

Analysis (Python with numpy, scipy, and matplotlib):

```
python analysis/analyze.py SESSION.zip --out results_01 --model perturb_E12.json
```

Files and measures are described in [FORMAT.md](FORMAT.md).

## Method

| Part | Origin |
|---|---|
| Formant tracking | After Audapter: linear prediction, choice of roots by bandwidth, prior, and continuity, average weighted by level. New: the root finder, and a cepstral lifter whose length follows the pitch period (0.65 of a period) |
| Formant shift | After Audapter: a zero pair at the tracked and a pole pair at the shifted frequency. Here it runs at the device rate, so the sound is not resampled, and the level is matched |
| Pitch shift | New: cycles are repeated or omitted at the pitch period, so formants keep their produced values. Audapter's time-domain shifter has the same purpose |
| Trials, export, delay test, analysis | New |

Audapter's root finder comes from *Numerical Recipes*, whose license does not allow redistribution, and was not used. See `NOTICE` for the license of Audapter.

Everything is plain JavaScript without a build step. One render quantum (2.67 ms) takes 0.08 ms in the median and 0.3 ms at the 99.9th percentile on the test machine, so WebAssembly was not needed.

## Measurements

Voices for these tests differ from those used to choose settings. Values are absolute errors in percent unless noted. Full tables are in `results/`.

**Formant tracking**, 70 synthetic vowels at 30 dB signal-to-noise ratio, beside Audapter's own code on the same sounds:

| Voice | Tracker | F1 median | F1 90th percentile | F2 median | F2 90th percentile |
|---|---|---|---|---|---|
| Low, 105 to 175 Hz | This page | 1.2 | 3.4 | 0.4 | 1.5 |
| | Audapter, default | 1.5 | 4.4 | 0.6 | 1.6 |
| | Audapter, with liftering | 2.0 | 5.2 | 0.5 | 1.7 |
| High, 200 to 320 Hz | This page | 1.6 | 4.1 | 0.4 | 1.7 |
| | Audapter, default | 4.2 | 14.3 | 1.3 | 2.8 |
| | Audapter, with liftering | 2.2 | 6.9 | 0.5 | 3.8 |

- At 20 dB the F1 median is 1.4 (low) and 1.8 (high). At 10 dB it is 2.9 and 7.5, with single errors near 50, so a quiet room matters.
- F0 is within 6 cents, without octave errors.
- On four recorded words that come with Audapter, F1 differs from Audapter's stored tracks by 0.5 and 1.3 (male voice) and 4.0 and 5.3 (female voice). On a recorded sentence, F1 differed from Praat by 13 in the median, so the settings are not established for connected speech.
- The tracker lags moving formants by 13 to 17 ms. The look-ahead setting trades this for delay.

**Shifts**, measured with Praat:

| Shift | Result |
|---|---|
| F1 +25% or −20%, F2 ±12% | F1 within 1.4 and F2 within 0.7 of the same voice synthesized with the shifted formants (medians); 90th percentile up to 3.0 (low) and 5.7 (high) |
| Pitch ±50 to ±200 cents | Within 1 cent in the median and 2 cents at the 10th and 90th percentiles; F1 as measured changes by 2 to 6 |
| Level | Changes by 0.5 dB or less |
| Harmonics-to-noise ratio | Falls by up to 1.1 dB (low) and 2.1 dB (high) with F1 shifts |
| Dropouts | None |
| No shift | Output equals input |

**From voice to analysis**, simulated speakers with known behavior, run through the page's own code (measured, true):

| Speaker | Compensation at 300 ms, % | At the end, % | Latency, ms | Adaptation, % | Aftereffect, % |
|---|---|---|---|---|---|
| F1 580 Hz, pitch 120 Hz | 31, 31 | 25, 25 | 111, 108 | 46, 45 | 41, 40 |
| Pitch shift, 120 Hz | 32, 31 | 24, 24 | 104, 110 | | |
| F1 731 Hz, pitch 210 Hz | 31, 28 | 25, 23 | 107, 107 | 56, 51 | 50, 47 |
| F1 560 Hz, pitch 255 Hz | 22, 29 | 19, 24 | 112, 108 | | |

Simulated speakers vary less than people, so these show the bias of the method and not the number of trials that a study needs.

The page computes the same measures in JavaScript (`app/results.js`). For the first speaker it gave 30.5% at 300 ms and 107 ms, against 30.7% and 108 ms from the Python script on the same recordings.

**Harmonics bias the size of F1 responses.** Ordinary linear prediction pulls F1 toward the nearest harmonic. For the first speaker, whose true responses to upward and downward shifts are 30 and 31%, the online tracks give 38 and 22%, and Praat gives a similar split. The analysis therefore fits the spectral envelope at the harmonics only (`analysis/harmonic_formants.py`), which gives 31 and 30%. For high voices errors of up to a quarter of the response remain. Use both directions of shift, and compare people with a model only through the same analysis.

## Delay and gain

- Inside the page: 0 ms for formant shifts. A pitch shift adds half the longest pitch period: 7.4 ms for a floor of 70 Hz and 3.9 ms for 140 Hz. Control trials get the same delay.
- Blocks: sound comes and goes in blocks of 128 samples, 2.7 ms at 48 kHz. This is part of the measured round trip and is not added to it. The analysis window of 20 ms delays only the estimate of the formants: the filters follow a moving formant 13 to 17 ms late, and the sound does not wait for them.
- Device: measured in Setup. One published measurement of a browser on a laptop from loudspeaker to microphone gave 14 ms (Firefox) and 19 ms (Chrome) with low-latency settings and 55 to 67 ms without ([Kaufman, 2021](https://www.lesswrong.com/posts/ooXEzrX7Y9Go6D7st/browser-audio-latency)).
- What the page asks for: the smallest output buffer, the smallest microphone buffer, no echo cancellation, noise suppression, gain control, or voice isolation, and the sampling rate of the headphones, which avoids one resampling.
- What it searches: Chrome passes microphone sound to Web Audio through a queue. The [source](https://github.com/chromium/chromium/blob/main/third_party/blink/renderer/modules/mediastream/webaudio_media_stream_audio_sink.cc) shows room for six reads and no step that shortens the queue again, so sound that piles up at the start or after a stall stays as delay. The page connects the microphone last, and **Find the shortest delay** reconnects it, measures each connection, compares the sampling rate of the device with 48 kHz, and ends on a connection within 1 ms of the shortest. How much this saves depends on the device; the search is tested only with a simulated queue.
- Firefox has no such queue. With processing of the voice switched off, as here, its [source](https://github.com/mozilla-firefox/firefox/blob/main/dom/media/GraphDriver.cpp) asks for the smallest buffer that the headphones offer, down to 128 samples. What remains there comes from the devices and their drivers.
- What it cannot change: with an AudioWorklet, Chrome renders on a second thread and holds one more output buffer. The converters and drivers add their own delay. A smaller render quantum (Chrome 153 and later) does not help while the output buffer is 128 samples or more.

- Laboratory systems with Audapter: 19 to 39 ms in total with default settings, 11 ms at best ([Kim, Wang, and Max, 2020](https://doi.org/10.1044/2020_JSLHR-19-00419)). That paper also cites slowing of speech from 25 ms and disfluency from 50 ms (Stuart et al., 2002).
- Adaptation to shifted formants fell by about half with 75 or 115 ms of delay ([Shiller, Mitsuya, and Max, 2020](https://doi.org/10.1016/j.neuroscience.2020.07.041)), and fell linearly with delay for F1 shifts ([Mitsuya, Munhall, and Purcell, 2017](https://doi.org/10.1121/1.4981139)).

**Gain.** The same sweeps (700 to 6000 Hz) give the gain from the headphones to the microphone: level received minus level sent. It is relative, depends on the volume settings and on the seal of the earpiece, and is not a sound pressure level. Its negative is the page level at which the voice is equally loud at the earpiece and at the microphone. The page cannot notice a changed volume; a repeated test reports a change of more than 2 dB.

**Speech level.** The meter shows the microphone level in dB full scale with a range for soft, good, and loud speech: within 6 dB of the speaker's own recording once Voice is done, and before that from 20 dB above the background to -12 dB. The limits are choices of this page and have not been checked with people.

**Loudness and the limiter.** The peak of the output stays at −12 dB full scale, and speech has peaks well above its average level, so more gain stops making a voice louder once its peaks reach the limit. The voice check in Setup finds this level (2 dB below the limit), and the page does not raise the gain beyond it. A louder voice then needs a higher system volume. Earlier versions excluded every trial in which the limiter lowered the output by more than 3 dB at any moment. Trials are now excluded only for a voice that is missing, too short, or overloaded, or for a mute; a median reduction of more than 3 dB in the analyzed part is reported. The limiter now holds for 20 ms after a peak and recovers in 150 ms. On a synthetic vowel with a median reduction of 5 to 8 dB, the shifted F1 stayed within 0.2% of its value without limiting (753 and 752 Hz); with the earlier limiter it fell to 736 to 744 Hz.

**The unaltered voice.** A speaker also hears the own voice through bone and air, without the shift. Studies raise the feedback, add noise, or both:

- Speech at about 80 dB SPL with speech-shaped noise at about 60 dB SPL ([Parrell and Niziolek, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7948141/); [the same levels in a study of repeated exposure](https://pmc.ncbi.nlm.nih.gov/articles/PMC8740748)).
- Vowels at 75 dB SPL with pink noise at 70 dB SPL ([Eckey and MacDonald, 2015](https://pub.dega-akustik.de/DAGA_2015/data/articles/000186.pdf)).
- According to PubMed, circumaural headphones and insert earphones gave no different compensation for shifted formants ([Mitsuya and Purcell, 2016](https://doi.org/10.1121/1.4968539)).

The design has a field for noise in all trials, in dB relative to the heard voice. It also plays between trials. −20 corresponds to the first two studies.

**Background noise.** Gain raises the background with the voice. Below the level of the background plus 3 dB, the page lowers the voice path by 20 dB. It returns within 1 ms and stays for 200 ms after the last sound. On 12 recorded phrases with noise 40, 30, and 20 dB below the speech, at most 1% of the speech blocks were lowered by more than 1 dB.

**Shifts toward neighboring vowels.** An F1-only shift of 25% up from the vowel in "bed" ends near the vowel in "bad", while the same shift down stays short of the F2 of the vowel in "bid" (averages for men: 530 and 1840, 660 and 1720, and 390 and 1990 Hz, [Peterson and Barney, 1952](https://www.cs.princeton.edu/courses/archive/spr99/cs325/formants.html)). The two directions can therefore sound unequal. A second within-trial design moves F1 and F2 together, by the same distance in mels toward each neighbor, along the line between the speaker's own vowels. Voice records these vowels. The design follows, according to PubMed, [Niziolek and Guenther (2013)](https://doi.org/10.1523/JNEUROSCI.1008-13.2013), who shifted vowels by 122 mels on average toward the neighboring vowels and took the response as the change opposite to the shift. The default here is 120 mels. In that study, compensation was more than three times greater for productions near a category boundary, so F1-only and vowel-directed shifts need not give the same response.

On synthetic voices at 95 to 150 Hz, shifts of 80 to 160 mels came out within about 4 mels in F1 and 2 in F2 in the median, with the largest error of the length at 26 mels. At 190 to 240 Hz the median error of F1 reached 17 mels (`node test/toward.js`). For a simulated speaker, the projected response at 300 ms was 30.3% against a true 31.1%.

**Automatic gain control.** The page asks the browser to leave it off, reads the setting back, and does not start a session while a browser reports it on. The delay test also compares the level of its first and last sweeps, which shows a gain that changes outside the browser.

**Trials with a held sound.** A trial starts only after 250 ms without a voice. The voice must last 50 ms to count, and a sound shorter than 250 ms before the shift is not taken as the voice. Shifts start 300 to 600 ms after voice onset by default, so that a baseline of 200 ms precedes them, and the bar asks for 1 s of voice after the shift. A trial in which the voice ends earlier is repeated once. In the first study of this kind, according to PubMed, compensation for a shift of F1 within a trial was estimated to begin less than 460 ms after its onset ([Purcell and Munhall, 2006](https://doi.org/10.1121/1.2173514)).

The page calls up to 25 ms typical of laboratory systems, up to 40 ms their upper end, and 75 ms or more too long.

## Safety

- The output starts at −30 dB and rises in steps of 2 dB, or 4 dB while the voice at the earpiece is measured to be more than 12 dB softer than at the microphone. Without a voice check it stops at −10 dB, and with one at the highest useful level. A limiter holds the peak at −12 dB full scale. With a sound level meter the limit can be set in dB(A), 85 by default.
- The page mutes itself when the output stays at the limit, as when headphones feed back into the microphone. The sound returns only after a press, and at −30 dB.
- Escape or Mute silences voice, noise, and test sweeps at any time. During a session it also pauses, and the trial is repeated.
- Use with study participants needs approval by an ethics board.

## Maeda's model in the page

The time-domain simulation in `vtsynth/vt_time.cpp` compiles to WebAssembly without changes. With 17 sections and yielding walls it takes 3 to 5% of real time at 10 to 48 kHz. A uniform tube gives F1 at 532 and F2 at 1472 Hz, as expected for 17 cm with yielding walls. It returns one sample per call and reads the area function on each call, so it can run in the same worklet and drive this page with simulated speech. Two steps remain: the articulatory model (`vtcalcs/src/lam_lib.c`) reads its factor tables from a file and would need them passed in memory, and a controller must supply articulator, glottal area, pressure, and pitch commands. `maeda/` has the wrapper and the speed test.

## Tests

```
npm install
npm test                                  # signal code, delay search, results, worklet in a second Web Audio implementation, and the page in jsdom
node test/toward.js                        # shifts toward neighboring vowels
node test/bench.js track /tmp/bench       # also: noise, shift, glide, pitch, timing
python analysis/bench_report.py /tmp/bench
python test/audapter/compare.py PATH_TO_audapter_mex /tmp/bench
node test/simulate.js "F1 within trials" /tmp/s1.zip .35 0 10 && python analysis/verify.py /tmp/s1.zip
```
