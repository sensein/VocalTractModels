import sys; sys.path.insert(0,'/root/blind'); sys.path.insert(0,'/tmp'); import draw; from voc import V as V0
V={w:p for L in draw.C.values() for w,p in L}; V.update({w:(p.split() if isinstance(p,str) else list(p)) for w,p in V0.items() if w not in V}); V.update(draw.F); FN=set(draw.F)|set('her it his to of'.split())
VOW=set('ɑ æ ʌ ə ɛ ɪ i ʊ u ɔ ɚ aɪ oʊ'.split())
def words(t): return [(V[w],next((j for j,x in enumerate(V[w]) if x in VOW and x!='ə' and not(w=='beside' and x=='i')),None),0 if w in FN and w not in('put','under','beside','not') else 1) for w in t.split()]
