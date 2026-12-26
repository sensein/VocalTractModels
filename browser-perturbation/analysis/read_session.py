"""Reads a session file of the perturbation page (see FORMAT.md)."""
import csv, io, json, pathlib, zipfile
import numpy as np

NUMERIC = {'trial', 'attempt', 'f1_shift', 'f2_shift', 'pitch_shift_cents', 'whole_trial', 'planned_onset_ms', 'planned_duration_ms', 'ramp_ms', 'voice_onset_s', 'shift_onset_s',
           'shift_offset_s', 'voice_offset_s', 'duration_s', 'input_peak', 'limiter_db', 'clock_jump_ms', 'gap_ms', 'muted'}

def _wav(b):
    assert b[:4] == b'RIFF' and b[8:12] == b'WAVE'; at = 12; ch = fs = None
    while at < len(b):
        k, n = b[at:at + 4], int.from_bytes(b[at + 4:at + 8], 'little')
        if k == b'fmt ':
            fmt, ch = int.from_bytes(b[at + 8:at + 10], 'little'), int.from_bytes(b[at + 10:at + 12], 'little'); fs = int.from_bytes(b[at + 12:at + 16], 'little'); assert fmt == 3, 'expected 32-bit float'
        if k == b'data': return np.frombuffer(b, '<f4', n // 4, at + 8).reshape(-1, ch).astype(float), fs
        at += 8 + n + (n & 1)
    raise ValueError('no data in WAV file')

class Session:
    """info: settings; trials: list of dicts, one per recording. audio(t) gives
    produced and heard sound, frames(t) the measurements made during the trial."""
    def __init__(self, path):
        path = pathlib.Path(path); self.z = zipfile.ZipFile(path) if path.is_file() else None; self.d = path
        self.info = json.loads(self._read('session.json')); assert self.info['format'] == 'browser-perturbation session', 'not a session file'
        rows = list(csv.DictReader(io.StringIO(self._read('trials.tsv').decode()), delimiter='\t', quoting=csv.QUOTE_NONE))
        self.trials = [{k: ((np.nan if v == 'n/a' else float(v)) if k in NUMERIC else (None if v == 'n/a' else v)) for k, v in r.items()} for r in rows]
    def _read(self, n): return self.z.read(n) if self.z else (self.d / n).read_bytes()
    def valid(self): return [t for t in self.trials if np.isfinite(t['voice_onset_s']) and not t['muted']]
    def audio(self, t): x, fs = _wav(self._read(t['audio_file'])); return x[:, 0], x[:, 1], fs
    def frames(self, t):
        r = self._read(t['frames_file']).decode().split('\n'); a = np.array([[float(v) for v in l.split('\t')] for l in r[1:] if l]); return {k: a[:, i] for i, k in enumerate(r[0].split('\t'))}
