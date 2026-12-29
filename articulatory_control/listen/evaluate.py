"""evalv.py in(v1.pkl) tag [cw]: phones (both recognizers) and optionally words, clean and in noise."""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); IN,TAG=sys.argv[1:3]; CW='cw' in sys.argv; SN=[None]+[float(v) for v in sys.argv if v.lstrip('-').isdigit()]; sys.argv=['x','none']
import pickle,subprocess,numpy as np; from compare import noisy; from film.phone_score import *; from swap import TX, FUNC; from film.recognizer import right_words, re
keys,V=pickle.load(open(IN,'rb')); L=pickle.load(open('/root/cw/film31.lab','rb')); SEGF={}
inp={(k,n):q for k,n,q in pickle.load(open('/root/prac/inputs.pkl','rb'))}
TF={0:'why did ken set the soggy net on top of his deck',1:'i have put blood on her two clean yellow shoes'}
def lab(k): 
    if k[0]=='item': return L[k[1]]
    q=inp[k]; return [p for p,*_ in q['seg'] if not p.endswith('+')]
def grp(k): return k[0] if k[0]!='film' else 'film '+k[1][0]
J=[((w,k,s),(y/abs(y).max()*.5 if s is None else (lambda z:z/abs(z).max()*.5)(noisy(y,s,7))).astype('float32'),16000) for w,v in V.items() for k,y in zip(keys,v) for s in SN]
pickle.dump(J,open(f'/root/cw/{TAG}.in','wb')); PY='/root/cw/.venv/bin/python'
for m in ('pasketti','adult'): subprocess.run([PY,'/root/cw/phones.py',f'/root/cw/{TAG}.in',f'/root/cw/{TAG}.{m}',m],check=True,capture_output=True)
S={}
for m in ('pasketti','adult'):
    for k,s,_ in pickle.load(open(f'/root/cw/{TAG}.{m}','rb'))['out']: S.setdefault((grp(k[1]),k[2]),{}).setdefault(k[0],{}).setdefault(m,[]).append(per(norm(lab(k[1]),1),norm(s)))
print('phone error rate, percent (pasketti / adult)')
for (g,s),d in sorted(S.items(),key=str): print(g.ljust(12),'clean' if s is None else f'{s:+.0f} dB',' | '.join(f'{w}: '+' / '.join('%2.0f'%(100*np.sum([sum(x[:3]) for x in d[w][m]])/np.sum([x[3] for x in d[w][m]])) for m in ('pasketti','adult')) for w in V))
if CW:
    J2=[j for j in J if j[0][1][0]!='item']; pickle.dump(J2,open(f'/root/cw/{TAG}.win','wb')); subprocess.run([PY,'/root/cw/cw.py',f'/root/cw/{TAG}.win',f'/root/cw/{TAG}.wout','turbo'],check=True,capture_output=True); from film.recognizer2 import FIX; D={}
    for k,t in pickle.load(open(f'/root/cw/{TAG}.wout','rb')):
        w=[]; [w.extend(FIX.get(u,u).split()) for u in re.sub(r"[^a-z0-9' ]",' ',t.lower().replace('’',"'")).split()]; T=(TX[k[1][1]] if k[1][0]=='prac' else TF[k[1][1][1]]).lower().split(); C=[u not in FUNC for u in T]; D.setdefault((grp(k[1]),k[2]),{}).setdefault(k[0],[]).append((right_words(T,w,C),sum(C),right_words(T,w),len(T)))
    print('content words right, all words right (CrisperWhisper 2.0 turbo)')
    for (g,s),d in sorted(D.items(),key=str): print(g.ljust(12),'clean' if s is None else f'{s:+.0f} dB',' | '.join(f'{w}: %d/%d, %d/%d'%tuple(np.sum(d[w],0)) for w in d))
