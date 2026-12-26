/* Guided examples. Times are on the clock of the sound track, as in data/film.json. Every number in the text was read from that file. */
const GUIDE = [
  { id: 'film', name: 'Reading the film', u: 'item5', rows: ['spec', 'marks', 'lip_gap_cm', 'jaw_opening_cm', 'tongue_body_y_cm'], steps: [
    { t: 9.54, text: 'This is an x-ray of a man speaking, seen from the side and facing right. He is Kenneth Stevens, who spent his career explaining how speech sounds are made. Air comes up from the lungs, passes the vocal folds in the larynx, and leaves through the mouth or the nose.' },
    { t: 9.54, text: 'The colored lines follow the parts that shape the sound. A solid line is an edge that shows in that frame. A dashed line was inferred, because the edge is faint or hidden.' },
    { t: 9.05, text: 'Press **Play**. One cursor moves through the film, the sound, and every plot. Blue is measured from the film and green from the sound. Orange, in later examples, is estimated by a computer model.' }] },
  { id: 'stop', name: 'A stop consonant', u: 'item1', view: [3.5, 4.3], rows: ['spec', 'marks', 'level', 'lip_gap_cm', 'jaw_opening_cm', 'velum_port_cm'], steps: [
    { t: 3.7, band: [3.652, 3.819], text: 'For /p/ the lips close. The lip opening falls to zero, and the spectrogram goes almost blank for 167 ms.' },
    { t: 3.822, band: [3.815, 3.835], text: 'When the lips part, the air that built up behind them escapes. That is the burst, the thin vertical line in the spectrogram.' },
    { t: 3.86, band: [3.819, 3.902], text: 'The voice starts only 83 ms after the burst. In English, this delay is a main difference between /p/ and /b/ at the start of a stressed syllable.' },
    { u: 'item7', view: [11.6, 12.4], t: 11.965, band: [11.957, 11.976], text: 'In /d/ there is hardly any delay. The voice carries on through the closure, and the vowel follows the burst after 19 ms.' }],
    note: 'The film has one picture every 33 ms, and picture and sound are matched to about 30 ms. That is why the lips can seem to part slightly before the burst.' },
  { id: 'vowels', name: 'Two vowels', u: 'item18', rows: ['spec', 'marks', 'tongue_body_y_cm', 'tongue_body_x_cm', 'jaw_opening_cm'], steps: [
    { t: 26.7, band: [26.533, 26.8], text: 'In /i/, as in "see", the body of the tongue is high and forward. The first resonance (F1) is low, near 300 Hz, and the second (F2) is high, near 2,000 Hz.' },
    { u: 'item5', t: 9.54, band: [9.4, 9.66], ghost: ['item18', 26.7], text: 'In /ɑ/, as in "father", the jaw drops and the tongue moves down and back. The white outline is the /i/ from the step before. F1 rises to about 650 Hz, and F2 falls to about 1,130 Hz.' },
    { u: 'item5', t: 9.54, ghost: ['item18', 26.7], text: 'As a rule, F1 rises when the tongue and jaw go down, and F2 rises when the tongue goes forward. The ear tells vowels apart mostly by these two.' }],
    note: 'Lip rounding matters too. In the explorer, compare hə\'tu with hə\'ti and watch the lips.' },
  { id: 'nose', name: 'Opening the nose', u: 'item8', view: [12.85, 13.75], rows: ['spec', 'marks', 'tongue_tip_y_cm', 'velum_port_cm', 'jaw_opening_cm'], steps: [
    { t: 13.23, band: [13.153, 13.344], text: 'For /n/ the tongue tip closes the mouth while the soft palate hangs away from the back wall of the throat. The sound leaves through the nose, so the spectrogram is weaker but not blank.' },
    { u: 'item7', view: [11.5, 12.4], t: 11.867, band: [11.778, 11.957], text: 'In /d/ the tongue does nearly the same, but the soft palate is pressed against the wall. The passage to the nose reads 0 in every frame of the closure.' },
    { u: 'item8', view: [12.85, 13.75], t: 13.363, band: [12.86, 13.153], text: 'The soft palate does not keep to the borders of the consonant. The passage was open before the word began, and it is still closing when the vowel starts.' }],
    note: 'X-ray films of four other speakers showed the same early opening (Moll and Daniloff, 1971).' },
  { id: 'pitch', name: 'What raises the pitch', u: 'item4', rows: ['marks', 'F0', 'level', 'ps', 'ct'], needs: 'voice', steps: [] },
  { id: 'muscles', name: 'Muscles of the tongue', u: 'item18', rows: ['marks', 'tongue_body_y_cm', 'tongue_body_x_cm', 'GGp', 'HG', 'SG', 'GGa', 'JO'], needs: 'inverse', pull: 1, steps: [] },
  { id: 'sentence', name: 'Sounds overlap', u: 'sentence1', view: [48.5, 49.95], rows: ['spec', 'marks', 'tongue_body_y_cm', 'tongue_tip_y_cm', 'velum_port_cm', 'jaw_opening_cm'], steps: [
    { t: 48.84, band: [48.73, 48.912], text: 'This is "soggy net on" from the sentence "Why did Ken set the soggy net on top of his deck?" In "soggy", the tongue rises by 1.6 cm toward the /g/ while the vowel before it is still sounding.' },
    { t: 49.607, band: [49.524, 49.788], text: 'In "net on", the soft palate starts to open during the burst of the /t/. The /n/ that needs it comes 0.26 s later.' },
    { t: 48.5, text: 'So the sounds of speech are not strung like beads. Each movement starts early and overlaps its neighbors. This is called coarticulation. Play the stretch at half speed to see it.' }] }];

const SYMBOLS = [['i', 'see'], ['ɪ', 'sit'], ['ɛ', 'bed'], ['æ', 'cat'], ['ɑ', 'father'], ['ɔ', 'on (this speaker)'], ['ʌ', 'cup'], ['ʊ', 'book'], ['u', 'boot'], ['ə', 'about'], ['ɚ', 'her'], ['aɪ', 'why'], ['oʊ', 'low'], ['ð', 'the'], ['ʃ', 'shoe'], ['j', 'yes'], ["'", 'stress on the next syllable']];
