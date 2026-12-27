# Film viewer

A web page that shows the 1962 x-ray film of Kenneth Stevens with its sound, the movements traced from it, and the muscle activity that a model estimates, all on one timeline. It has guided examples for readers new to speech science, an explorer for all 31 items and both sentences, and an About page with sources.

| Path | Content |
|---|---|
| `index.html`, `style.css`, `js/` | The page. Plain JavaScript, no build step, no libraries |
| `js/guide.js` | Text and settings of the guided examples |
| `js/refs.js` | Sources on the About page |
| `js/sounds.js` | Comparison of muscles across vowels and consonants |
| `data/film.json` | Signals, events, and model output for each utterance |
| `data/outlines.json` | Outline of the vocal tract, one record per film frame, in tenths of a film pixel |
| `tools/export.py` | Writes both data files |
| `publish.sh` | Puts the page on GitHub Pages |

## The film is not here
Its rights holder is not known, so the picture and the sound are not in this repository. The page looks for `media/film.mp4` (ignored by git) and then for the public dataset [satrajit/ken-stevens-xray-film](https://huggingface.co/datasets/satrajit/ken-stevens-xray-film). Without the film, the outline and all plots still work. The spectrogram is computed in the browser from the film's sound.

## Run
```
python -m http.server 8000      # in this folder, then open http://localhost:8000
```

## Publish
`sh publish.sh` copies the page to the folder `film-viewer/` of the branch `gh-pages`, which GitHub serves at https://sensein.group/VocalTractModels/film-viewer/. Other files on that branch are left as they are. The film is never copied: the public page loads it from the dataset.

## Refresh the data
```
python tools/export.py --film DATASET_FOLDER --model ../articulatory_control --inputs MODEL_OUTPUT_FOLDER
```
Needs Python 3 with NumPy and SciPy, and FFmpeg. `--inputs` holds the time series written by the fits in `articulatory_control` (`muscles.pkl`, `voice.pkl`, `opt_*.pkl`, `fit_film.pkl`, `mc_*.pkl`) and the jaw tracking (`rigid.npz` from `film/track_rigid.py`), which is used only while the outline table has no jaw. Whatever is missing is left out of the page. Numbers in the examples on pitch and muscles are computed from the data when the page opens. The other examples have their numbers in `js/guide.js`, to be checked after a change of the traces.

## One clock
All times are on the clock of the sound track. The picture of this copy drifts against the sound, so film frame `f` is shown at `f / 30.00517 + sound_minus_picture_s` of its utterance. Browsers also differ in how they cut the start of compressed sound. The page measures that offset against the level curve in `data/film.json` and corrects it.

## Checked
In Chromium: frames match the film, 406 displayed movement values and their frame times match `tracks.csv`, and the cursor stays within about 6 ms of the sound at full, half, and quarter speed. Not tested in Safari or Firefox.

## Limits
- An AI system made the tracings and the sound marks. No person has checked them.
- The film does not show the corners of the mouth, so the muscles that spread the lips are not constrained by it.
- The jaw is one shape, read once and moved with the tracked jaw. It is not traced in each frame.
- The comparison of sounds rests on one item for some sounds, and leaves out consonants after the vowel, which lie beyond the stretch that the model was fitted to.
- Muscle activity, lung pressure, and pressure in the mouth are model estimates, not recordings. The muscles are provisional: the tongue is a rigid disk. The three muscles that move the tongue tip follow a tracing that is too smooth in fast movements, so they are hidden (`HIDDEN` in `js/signals.js`).
