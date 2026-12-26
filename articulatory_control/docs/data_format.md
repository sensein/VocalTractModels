# Data format for perturbation recordings

`people/session.py` reads one folder per session and returns that person's control parameters. The same reader works for browser recordings and for data converted from other systems.

| File | Content |
|---|---|
| `session.json` | `format` (1), `speaker` (a random code, no name), `hop_ms`, `loop_latency_ms` (microphone to ear), `vowel`, and notes on the device |
| `trials.csv` | One row per trial, in the order spoken |
| `tracks.csv` | F0 and formants of what the person produced, before any shift |

## trials.csv
| Column | Meaning |
|---|---|
| `trial` | Number from 1, without gaps, unusable trials included |
| `phase` | `baseline` for the first unshifted trials, then any label |
| `word` | What was said |
| `shift_F0_log`, `shift_F1_log`, `shift_F2_log` | Natural log of heard over produced frequency; 0 when unshifted. 100 cents is 0.0578 |
| `shift_onset_ms` | Start of the shift after voice onset; 0 when the whole vowel is shifted |
| `masked` | 1 when noise replaced auditory feedback |
| `exclude` | 1 when the trial cannot be measured (mispronounced, tracking failed). The row stays, because the shift was still heard |

## tracks.csv
Columns `trial`, `time_ms`, `F0_hz`, `F1_hz`, `F2_hz`, with time from voice onset in steps of 5 ms. Leave a cell empty where a value could not be measured. Report the produced sound: a page that shifts formants must log the values before the shift.

## Measures
- All curves are the log of the ratio to the person's own baseline at the same time in the vowel, so people with different vocal tracts can be compared.
- Compensation is the change within a trial, 150 to 250 ms after the shift begins and later. Its delay gives the auditory delay, after the loop latency is subtracted.
- Adaptation is the change in the first 100 ms of a trial, before feedback can act.
- The fit uses the whole curve of every trial and returns auditory gain (`gA`, 1/s), somatosensory gain (`gS`, 1/s), auditory delay (`tauA`, s), and learning rate (`lam`, share of the feedback command stored per trial).

## Design
In simulated talkers with the noise of published data, 160 trials are enough to rank people on all four parameters. Unexpected shifts give the auditory gain and delay best, and a sustained shift gives the somatosensory gain and learning rate best (`results/recovery.json`). A session of about 80 unexpected-shift trials and 80 sustained-shift trials with some masked trials covers both. Excluded trials are dropped from the fit, and the learning they caused is not modeled.
