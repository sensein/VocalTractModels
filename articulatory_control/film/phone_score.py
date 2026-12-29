"""Phone sequences from two phoneme recognizers, scored against intended sounds: DrivenData's pasketti-phonetic (WavLM, children's speech) and wav2vec2-lv-60-espeak-cv-ft (adult speech). Symbols are brought to one set first."""
import numpy as np, re
from film.recognizer import align
ONE = {'iː': 'i', 'uː': 'u', 'ʉ': 'u', 'ʉː': 'u', 'ɔː': 'ɑ', 'ɔ': 'ɑ', 'ɑː': 'ɑ', 'ɒ': 'ɑ', 'a': 'ɑ', 'aː': 'ɑ', 'ɐ': 'ʌ', 'ə': 'ʌ', 'ɜː': 'ɚ', 'ɝ': 'ɚ', 'ɜ': 'ɚ', 'oː': 'oʊ', 'o': 'oʊ', 'əʊ': 'oʊ', 'ɡ': 'g', 'ɫ': 'l', 'ɬ': 'l', 'r': 'ɹ', 'ɾ': 'd', 'e': 'eɪ', 'eː': 'eɪ', 'ʤ': 'dʒ', 'ʧ': 'tʃ', 'ᵻ': 'ɪ', 'ɨ': 'ɪ', 'əl': 'l', 'n̩': 'n', 'ʔ': None, '|': None, '̃': None, 'ː': None, '<blank>': None}
TWO_ = {('ɑ', 'ɪ'): 'aɪ', ('a', 'ɪ'): 'aɪ', ('o', 'ʊ'): 'oʊ', ('ə', 'ʊ'): 'oʊ', ('ə', 'u'): 'oʊ', ('ɑ', 'ʊ'): 'aʊ', ('a', 'ʊ'): 'aʊ', ('e', 'ɪ'): 'eɪ', ('ɛ', 'ɪ'): 'eɪ', ('ɔ', 'ɪ'): 'ɔɪ'}
def norm(s, labels=False):
    o = []; s = list(s); i = 0; tie = [k for k, x in enumerate(s) if x == '͡']; j = set(k + 1 for k in tie) | set(k - 1 for k in tie)
    while i < len(s):
        x = s[i]
        if i + 2 < len(s) and s[i + 1] == '͡': o.append(TWO_.get((x, s[i + 2]), ONE.get(x, x))); i += 3 if (x, s[i + 2]) in TWO_ else 2; continue
        if i + 1 < len(s) and not labels and (x, s[i + 1]) in TWO_: o.append(TWO_[(x, s[i + 1])]); i += 2; continue
        x = ONE.get(x, x); i += 1
        if x is not None: o.append(x)
    return o
def per(ref, heard):
    """Errors (wrong, missed, added) and number of sounds."""
    P = align(ref, heard); return sum(a is not None and b is not None and a != b for a, b, _ in P), sum(b is None for a, b, _ in P), sum(a is None for a, b, _ in P), len(ref)
def confusions(pairs):
    C = {}
    for r, h in pairs:
        for a, b, _ in align(r, h): C.setdefault(a, {}).setdefault(b, 0); C[a][b] += 1
    return C
