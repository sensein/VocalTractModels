# Session files

A session downloads as one ZIP file, `sub-<code>_<UTC time>.zip`. Tables are tab-separated with a header row, and missing values are `n/a`. A download without sound ends in `_no-sound`, has no folder `audio`, and has `sound: false` in `session.json`; formants then come from the live tracks, which are less accurate. `analysis/read_session.py` reads the file with numpy alone.

| File | Content |
|---|---|
| `session.json` | All settings: design, engine settings, calibration of the speaker, delay of the device, sound level, and what the browser reported about the device |
| `results.json` | Counts of usable trials and, if they were computed in the page, its measures and curves |
| `trials.tsv`, `trials.json` | One row per recording, and the meaning of each column |
| `audio/trial-001_audio.wav` | 32-bit float, two channels: 1 is the produced sound (microphone), 2 is the heard sound (sent to the headphones) |
| `frames/trial-001_frames.tsv`, `frames.json` | One row per 128 samples: level, voicing, F0, produced and heard F1 and F2, state of the trial, gain; and the meaning of each column |

## Times

- Times are in seconds from the first sample of the recording. The two channels share one clock.
- `shift_onset_s` is the first shifted sample in the heard channel. For control trials it is the time at which a shift would have started, so that trials can be aligned. A pitch shift begins at the next pitch cycle after this time.
- The heard sound reaches the ear after the output delay of the device. The response enters the recording after the input delay. The sum of the two is `deviceDelay.medianMs` in `session.json`. **Latency from the ear is the latency in the recording minus this value.**
- `processingDelayMs` is the delay inside the page. The delay from mouth to ear is about `deviceDelay.medianMs + processingDelayMs`.

## Trials that count

Of several recordings of one trial, the one with the fewest problems is used. A recording is excluded if no voice was found, the voice ended before 300 ms after the shift, the microphone was overloaded (above 0.98), or the sound was muted. The page also reports, without excluding: a voice that ended 300 to 900 ms after the shift, a median reduction by the limiter of more than 3 dB (`limiter_median_db`), a voice that was on when the recording started, a soft voice, and possible loss of sound. `noise_level_db` is the level of noise in the heard channel.

## Fields of `session.json`

| Field | Content |
|---|---|
| `design` | The design; the same JSON that the page saves and loads |
| `engine` | Prediction order, window, lifter, priors, thresholds, pitch range, look-ahead, limiter |
| `gainDb` | Output gain at the end of the session |
| `deviceDelay` | Median, range, and number of sweeps; `gainDb`, the gain from headphones to microphone (`null` with a cable); `gapMs`, sound lost during the test; `before`, the test before it. `null` if not measured |
| `delaySearch` | Round trip of each connection in the search for the shortest delay |
| `levels` | Voice check: speech, background, and peak level in dB full scale, the highest useful gain at that time, and `gateDb`, the level below which the voice path is lowered |
| `vowels` | The speaker's own vowels in Hz, for designs with `toward`. Their shifts are in mels (`shift_unit` in `trials.tsv`), and measures are projected on the direction opposite to the shift |
| `leakage` | Result of the leakage check |
| `calibration` | Levels, median F0, F1, and F2, and the prediction orders that were compared |
| `soundLevel` | Reading of the sound level meter and the largest level allowed; `null` if not calibrated |
| `device` | Names, sampling rate, latencies reported by the browser, and whether echo cancellation, noise suppression, or gain control stayed on |

## Measures

`analysis/analyze.py` writes `measures.json` with the keys of `perturb_E12.json` of the control model.

| Key | Definition |
|---|---|
| `E1.*.curve` | (control − shifted) / control of F1, F2, or F0, every 5 ms; positive when it opposes an upward shift; for downward shifts the sign is turned |
| `comp_300ms`, `comp_end` | Mean from 275 to 325 ms and from 750 to 900 ms after the shift reached the ear, in percent of the shift |
| `latency_ms` | Change point: zero, then a line, fitted up to 70% of the first peak. The comparison applies the same rule to the curve of the model |
| `ci95` | Bootstrap over trials |
| `E2` | For each hold and washout trial [early, middle], in percent of the shift. Early is 50 to 110 ms after voice onset, before feedback of the same trial can act, and stands for the feedforward command |
| `adaptation`, `aftereffect` | Mean early value of the last ten hold trials and of the first five washout trials |
