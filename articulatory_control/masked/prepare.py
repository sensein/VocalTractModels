"""Turns recordings with aligned sounds into the items that net.py learns from.

    python masked/prepare.py --sound LibriTTS/train-clean-100 --marks alignments/train-clean-100 --out shards --part 0 --parts 50

--sound: folder with .wav or .flac files. --marks: folder with Montreal Forced Aligner TextGrids of the same names (tiers "words" and "phones", ARPABET with stress digits).
Each part writes one file. SPARC (package speech-articulatory-coding) reads the movements and the speaker's code."""
import argparse, glob, os, pickle, re, sys
import numpy as np
from scipy import signal
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ARPA = dict(IY='i', IH='ɪ', EH='ɛ', AE='æ', AA='ɑ', AO='ɑ', AH='ʌ', UH='ʊ', UW='u', AY='aɪ', OW='oʊ', ER='ɚ', EY='eɪ', AW='aʊ', OY='ɔɪ', P='p', T='t', K='k', B='b', D='d', G='g', S='s', Z='z', SH='ʃ', ZH='ʒ', F='f', V='v', DH='ð', TH='θ', N='n', M='m', NG='ŋ', L='l', W='w', Y='j', HH='h', R='ɹ', CH='tʃ', JH='dʒ')
FUNC = set('a an the of to in on at by for from with as and or but if than that this these those is are was were be been am has have had do does did not no he she it they we you i his her its their our your my him them us me who which what so up out will would can could shall should may might must'.split())
def tiers(path):
    """TextGrid in long or short form -> {tier name: [(start, end, label)]}."""
    s = open(path, encoding='utf8').read(); o = {}
    for part in re.split(r'"IntervalTier"', s)[1:]:
        q = re.findall(r'"([^"]*)"|(-?\d+\.?\d*(?:[eE]-?\d+)?)(?![^\n]*\]:)', part); name = q[0][0]; v = [a if b == '' else float(b) for a, b in q[1:]]; v = v[3:]; iv = []; i = 0          # after start, end, and count
        while i + 2 < len(v) + 0 and isinstance(v[i], float) and isinstance(v[i + 1], float) and isinstance(v[i + 2], str): iv.append((v[i], v[i + 1], v[i + 2])); i += 3
        o[name] = iv
    return o
def sounds(path):
    """Words as [(sounds, place of the stressed sound, content word)], edges of the sounds, and pauses inside, which end an item."""
    t = tiers(path); W = [w for w in t['words'] if w[2].strip()]; P = [p for p in t['phones'] if re.match('[A-Z]', p[2]) and re.sub(r'\d', '', p[2]) in ARPA]; runs = [[]]; last = None
    for a, b, w in W:
        ph = [p for p in P if p[0] >= a - .002 and p[1] <= b + .002]
        if not ph: continue
        if last is not None and ph[0][0] - last > .06: runs.append([])
        runs[-1].append((w.lower(), ph)); last = ph[-1][1]
    o = []
    for r in runs:
        if sum(len(p) for _, p in r) < 6: continue
        ws = []; ed = [r[0][1][0][0]]
        for w, ph in r:
            v = ['ə' if p[2] == 'AH0' else ARPA[re.sub(r'\d', '', p[2])] for p in ph]; st = next((i for i, p in enumerate(ph) if p[2].endswith('1')), None); ws.append((v, st, w not in FUNC)); ed += [p[1] for p in ph]
        o.append((ws, np.array(ed)))
    return o
def main():
    a = argparse.ArgumentParser(); [a.add_argument('--' + k, required=True) for k in ('sound', 'marks', 'out')]; a.add_argument('--part', type=int, default=0); a.add_argument('--parts', type=int, default=1); a.add_argument('--limit', type=int, default=0); a = a.parse_args()
    import soundfile, torch; from masked import data; from sparc import load_model
    F = sorted(f for e in ('wav', 'flac') for f in glob.glob(f'{a.sound}/**/*.{e}', recursive=True))[a.part::a.parts]; F = F[:a.limit] if a.limit else F; m = load_model('en', device='cuda' if torch.cuda.is_available() else 'cpu'); O = []; bad = 0
    for f in F:
        g = os.path.join(a.marks, os.path.splitext(os.path.relpath(f, a.sound))[0] + '.TextGrid')
        if not os.path.exists(g): bad += 1; continue
        try:
            y, fs = soundfile.read(f); y = y if y.ndim == 1 else y[:, 0]; y = signal.resample_poly(y, 16000, fs) if fs != 16000 else y; c = m.encode(y.astype('float32'))
            for ws, ed in sounds(g): O.append(data.item(ws, ed, y, np.asarray(c['ema']), np.asarray(c['loudness']).ravel(), spk=np.asarray(c['spk_emb']).ravel(), name=os.path.basename(f)))
        except Exception as e: bad += 1; print(f, repr(e)[:200], flush=True)
    os.makedirs(a.out, exist_ok=True); pickle.dump(O, open(f'{a.out}/{a.part:04d}.pkl', 'wb')); print(len(F), 'files', len(O), 'items', bad, 'left out')
if __name__ == '__main__': main()
