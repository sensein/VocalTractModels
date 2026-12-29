/* What each row shows, in words for a reader who is new to speech science.
   src: 'film' measured from the picture, 'sound' measured from the sound, 'model' estimated by the model. */
const GROUPS = [
  { id: 'sound', name: 'Sound', src: 'sound' },
  { id: 'move', name: 'Movement', src: 'film' },
  { id: 'voice', name: 'Breathing and voice', src: 'model' },
  { id: 'tongue', name: 'Jaw and tongue muscles', src: 'model' },
  { id: 'face', name: 'Lip muscles', src: 'model' }];

/* Muscles left off the page for now. They move the tongue tip, whose tracing is being corrected. Empty this list to show them again. */
const HIDDEN = ['SL', 'IL', 'TV'];

const SIGNALS = [
  { id: 'spec', g: 'sound', name: 'Spectrogram', unit: 'kHz', h: 132, src: 'sound', kind: 'spec',
    text: 'Energy in the sound at each moment, from low frequencies at the bottom to 5 kHz at the top. Vowels show dark bands, called formants (F1, F2, F3). They are resonances of the space between the vocal folds and the lips, so they move when the tongue, jaw, or lips move. A stop consonant shows a gap and then a thin vertical burst.',
    how: 'Computed in this page from the film\'s sound track with a 6 ms window. Lines: formants by linear prediction, with a random error of about 2% in F1. They are drawn only in vowels, glides, and /l/.' },
  { id: 'marks', g: 'sound', name: 'Sounds and events', unit: '', h: 46, src: 'sound', kind: 'marks',
    text: 'Speech symbols over the stretch of sound they belong to, and marks where the sound changes abruptly: closure, release, start and end of voicing, and the edges of a nasal or a fricative.',
    how: 'Marks follow the landmark labels of the MIT feature-cue scheme: Sc and Sr for stop closure and release, Fc and Fr for fricatives, Nc and Nr for nasals. An AI system placed them, and no person has checked them.' },
  { id: 'F0', g: 'sound', name: 'Pitch (F0)', unit: 'Hz', h: 56, src: 'sound', lo: 65, hi: 185, d: 0, get: u => [line(u.sound, 'F0')], model: m => m.voice && line(m.voice, 'F0'),
    text: 'How many times per second the vocal folds open and close. The ear hears it as pitch.',
    how: 'Measured by autocorrelation every 5 ms. The model line is the pitch that its vocal folds produce from lung pressure and cricothyroid activity.' },
  { id: 'level', g: 'sound', name: 'Level', unit: 'dB', h: 48, src: 'sound', lo: -45, hi: 2, d: 0, get: u => [line(u.sound, 'level')],
    text: 'Loudness of the sound, relative to the loudest moment of the film.', how: 'Mean power in a 10 ms window. The recording level is not known, so only differences carry information.' },

  mv('lip_gap_cm', 'Lip opening', -.35, 2.1, 'Distance between the lips. It reaches zero when the lips close for /p/, /b/, and /m/.', 'Negative values mean that the traced lips overlap, because soft tissue is pressed flat.'),
  { id: 'lipfront', g: 'move', name: 'Lip protrusion', unit: 'cm', h: 44, src: 'film', lo: .3, hi: 2.3, d: 2, get: u => [film(u, 'upper_lip_front_cm', 'upper'), film(u, 'lower_lip_front_cm', 'lower', 1)],
    text: 'How far forward the lips reach. They push forward in rounded vowels such as /u/. Solid: upper lip. Dotted: lower lip.', how: 'The front of the lips is faint on the film. In test frames, the trace was within 0.2 mm of points marked by the AI system at the median, and within 0.7 mm in nine frames of ten.' },
  mv('jaw_opening_cm', 'Jaw opening', 0, 1.6, 'How far the lower jaw has dropped. It opens most in low vowels such as /ɑ/.', 'The jaw is bone and shows clearly, so this is the most certain movement.'),
  mv('tongue_body_y_cm', 'Tongue height', -1.1, 1.25, 'Height of the body of the tongue. High in /i/ and /u/ and in /k/ and /g/, low in /ɑ/.', 'Position of a model tongue fitted to the traced outline, relative to a neutral position.'),
  mv('tongue_body_x_cm', 'Tongue front to back', -1.6, .4, 'Position of the body of the tongue along the mouth. Up on this plot is toward the lips. Front in /i/, back in /ɑ/.', 'Position of a model tongue fitted to the traced outline, relative to a neutral position.'),
  mv('tongue_tip_y_cm', 'Tongue tip height', -.4, 2.7, 'Height of the front end of the tongue. It touches the ridge behind the upper teeth in /t/, /d/, and /n/.', 'During closures that are heard in the sound, the trace is required to touch the palate.'),
  mv('velum_port_cm', 'Opening to the nose', 0, 1.15, 'Width of the passage between the soft palate (velum) and the back wall of the throat. When it is open, sound and air pass through the nose, as in /n/.', 'Values of 0.03 to 0.1 cm are uncertain and may mean a closed passage.'),
  mv('larynx_height_cm', 'Larynx height', -.45, .85, 'Height of the larynx, which holds the vocal folds. Lowering it makes the throat longer and lowers the resonances.', 'Followed as a pattern around the cartilages, relative to its median.'),

  { id: 'ps', g: 'voice', name: 'Lung pressure', unit: 'cm H₂O', h: 48, src: 'model', lo: 0, hi: 13, d: 1, model: m => m.voice && line(m.voice, 'ps'), own: 1,
    text: 'Air pressure below the vocal folds. It drives the vibration of the folds, and more pressure makes the voice louder.', how: 'Estimated from pitch and loudness by running a vocal fold model backward. The recording level is unknown, so the median was set to 7 cm H₂O and only changes carry information. Where the voice is silent, the line only bridges the gap.' },
  { id: 'ct', g: 'voice', name: 'Cricothyroid', unit: '%', h: 48, src: 'model', lo: 0, hi: 50, d: 0, model: m => m.voice && line(m.voice, 'ct'), own: 1,
    text: 'A muscle of the larynx that stretches the vocal folds. Stretched folds vibrate faster, so it raises the pitch.', how: 'Estimated together with lung pressure. The other muscles of the larynx were held constant in this estimate, so any change they made appears here.' },
  { id: 'oral', g: 'voice', name: 'Pressure in the mouth', unit: 'cm H₂O', h: 44, src: 'model', lo: -4, hi: 9, d: 1, model: m => m.whole && line(m.whole, 'oral'), own: 1,
    text: 'Air pressure behind the closure of a consonant. It builds up while the mouth is closed and drives the burst at the release.', how: 'Computed from the model\'s airflow. Nothing in the film measures it.' },

  mu('GGp', 'Genioglossus, rear part', 'tongue', 'Runs from the chin to the root of the tongue. It pulls the root forward, which pushes the body of the tongue up and forward.', 'Recordings from tongue muscles agree: it is most active in high vowels, mainly front ones. Agreement is expected in part, because no other muscle in the model pulls the tongue forward and up.'),
  mu('GGa', 'Genioglossus, front part', 'tongue', 'Runs from the chin to the upper surface of the tongue. It pulls the middle of the tongue down and forward.', 'Recordings disagree with the model here: two speakers used it most in front vowels, and the model uses it most in /ɑ/. That use depends on an assumed direction of pull. A tongue model that changes shape (Perrier and others, 2003) also uses it in /ɑ/.'),
  mu('SG', 'Styloglossus', 'tongue', 'Runs from the base of the skull to the side of the tongue. It pulls the tongue up and back.', 'Recordings disagree with the model in part: they show it most active in high back vowels. The model uses it most in /ɑ/ and /k/, and next in /ʊ/ and /u/. A tongue model that changes shape (Perrier and others, 2003) uses it for /u/ and /k/.'),
  mu('HG', 'Hyoglossus', 'tongue', 'Runs from the hyoid bone, above the larynx, up into the tongue. It pulls the tongue down and back.', 'Recordings from two speakers agree: it is active in low and back vowels.'),
  mu('MH', 'Mylohyoid', 'tongue', 'The floor of the mouth. It lifts the tongue as a whole.'),
  mu('SL', 'Superior longitudinal', 'tongue', 'Runs along the top of the tongue and curls the tip up.', 'Not reliable yet. The tongue tip was traced too smoothly in fast movements, and this muscle mainly moves the tip in the model. Values near 100% mark places where the model reaches its limit.'),
  mu('IL', 'Inferior longitudinal', 'tongue', 'Runs along the underside of the tongue and draws the tip down.', 'Not reliable yet. The tongue tip was traced too smoothly in fast movements, and this muscle mainly moves the tip in the model. Values near 100% mark places where the model reaches its limit.'),
  mu('TV', 'Transverse', 'tongue', 'Runs from side to side. It narrows the tongue, which lengthens it and moves the tip forward.', 'Not reliable yet. The tongue tip was traced too smoothly in fast movements, and this muscle only moves the tip in the model.'),
  mu('JC', 'Jaw closers', 'tongue', 'The muscles that raise the jaw, taken together.', 'Less certain than the tongue muscles: other solutions that follow the film equally well use the jaw muscles differently.'),
  mu('JO', 'Jaw openers', 'tongue', 'The muscles that lower the jaw, taken together.', 'Less certain than the tongue muscles: other solutions that follow the film equally well use the jaw muscles differently.'),
  mu('OOP', 'Orbicularis oris, outer part', 'face', 'The outer ring of muscle around the mouth. It pushes the lips forward and draws the corners in.'),
  mu('OOS', 'Orbicularis oris, upper edge', 'face', 'The inner ring in the upper lip. It closes the lips.'),
  mu('OOI', 'Orbicularis oris, lower edge', 'face', 'The inner ring in the lower lip. It closes the lips.'),
  mu('MEN', 'Mentalis', 'face', 'A muscle of the chin that raises the lower lip and pushes it forward.'),
  mu('LLS', 'Upper lip raiser', 'face', 'Levator labii superioris, which lifts the upper lip.'),
  mu('DLI', 'Lower lip lowerer', 'face', 'Depressor labii inferioris, which pulls the lower lip down.'),
  mu('RB', 'Risorius and buccinator', 'face', 'Muscles of the cheek that draw the corners of the mouth out and back.', 'The film is taken from the side and does not show the corners of the mouth, so this one is hardly constrained.')].filter(s => !HIDDEN.includes(s.id));

function mv(key, name, lo, hi, text, how) { return { id: key, g: 'move', name, unit: 'cm', h: 48, src: 'film', lo, hi, d: 2, get: u => [film(u, key)], model: m => m.move && m.move[key] && { t0: m.t0, dt: m.dt, v: m.move[key] }, text, how: 'Traced on every film frame (30 per second), so each dot is one frame. ' + (how || '') }; }
function mu(key, name, g, text, how) { return { id: key, g, name, unit: '%', h: 50, src: 'model', lo: 0, hi: 100, d: 0, solid: 1, own: 1, model: m => m.act && m.act[key] && { t0: m.t0, dt: m.dt, v: m.act[key] }, text, how: 'Activation as a share of the largest force the model allows, which is an assumed value. ' + (how || '') }; }
function line(o, k) { return { t0: o.t0, dt: o.dt, v: o[k] }; }
function film(u, k, label, dotted) { return { t0: u.frames[0] / FPS + u.lag, dt: 1 / FPS, v: u.move[k], frames: 1, label, dotted }; }

const MODELS = {
  inverse: { name: 'Muscles fitted to the film', text: 'Ten muscles whose activity was found by working backward from the movement of the jaw and tongue. It follows the film closely by construction. Provisional, because the tongue is a rigid disk in this model. Three of the ten, which move the tongue tip, are hidden until the tip has been traced again.', lack: 'No muscles yet for the lips, the soft palate, or the height of the larynx.' },
  diva_muscle: { name: 'DIVA, muscle commands', text: 'A controller that learned the item from feedback, as in the DIVA model, by commanding 17 muscles. Shown with feedback off, after learning. Provisional, because it uses the same rigid tongue. The three that move the tongue tip are hidden until the tip has been traced again.', lack: 'No muscles yet for the soft palate or the height of the larynx, which follow position commands.' },
  diva_position: { name: 'DIVA, position commands', text: 'The same controller, commanding positions of the jaw, tongue, and lips instead of muscles.', lack: 'It has no muscles.' },
  whole: { name: 'Whole path optimized', text: 'Commands for the whole utterance were adjusted together until movement, formants, and closures matched.', lack: 'The commands are positions, so it has no muscles.' } };

const VOW = { 'ɛ': ['eh', 'bed'], 'ɑ': ['ah', 'father'], 'i': ['ee', 'see'], 'ɪ': ['ih', 'sit'], 'æ': ['a', 'cat'], 'ʊ': ['uu', 'book'], 'u': ['oo', 'boot'], 'ə': ['uh', 'about'] };
function gloss(n) { if (n.length > 8) return ''; const s = n.split("'"); const f = p => [...p].map(c => VOW[c] ? VOW[c][0] : c).join(''); return s.length > 1 ? f(s[0]) + '-' + f(s[1]).toUpperCase() : f(n); }
