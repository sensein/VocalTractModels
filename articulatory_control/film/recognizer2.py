"""A stronger recognizer (Whisper, small English model, run with faster-whisper), scored like film/recognizer.py. It fills in fluent words on unclear sound, so its counts are read against the same words scored on other sentences."""
import os; os.environ.setdefault('HF_HUB_DISABLE_TELEMETRY', '1')
from film.recognizer import *; _M = {}
def model(name='small.en', threads=4):
    from faster_whisper import WhisperModel
    if name not in _M: _M[name] = WhisperModel(name, device='cpu', compute_type='int8', cpu_threads=threads)
    return _M[name]
FIX = {"i've": 'i have', "didn't": 'did not', "it's": 'it is', "he's": 'he is', "she's": 'she is', "that's": 'that is', '10': 'ten', '2': 'two', '6': 'six', '9': 'nine', "won't": 'will not', "they'll": 'they will', "i'll": 'i will', "we'll": 'we will'}
def hear(x, fs, n=3, name='small.en'):
    o = []
    for c in COPIES[:n]:
        y = np.frombuffer(copy(x, fs, *c), '<i2').astype('float32') / 32768; y = np.r_[np.zeros(4000, 'float32'), y, np.zeros(8000, 'float32')]; s, _ = model(name).transcribe(y, language='en', beam_size=5, temperature=0., condition_on_previous_text=False, without_timestamps=True, no_speech_threshold=None, log_prob_threshold=None, compression_ratio_threshold=None); w = []
        for t in re.sub(r"[^a-z0-9' ]", ' ', ' '.join(q.text for q in s).lower().replace('’', "'")).split(): w += FIX.get(t, t).split()
        o.append(w)
    return o
