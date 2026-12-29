"""ev2.py tag [cw] name=file ...: scores of {key: {y, seg}} sets on the practice sentences."""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); A=sys.argv[1:]; sys.argv=['x','none']
import pickle,subprocess,numpy as np,json; from compare import noisy; from film.phone_score import *; from swap import FUNC; from film.recognizer import right_words,re; from film.recognizer2 import FIX
import draw_v; TAG=A[0]; CW='cw' in A; F=dict(a.split('=') for a in A if '=' in a); TX=json.load(open('/root/prac/sentences.json')); S={n:pickle.load(open(f,'rb')) for n,f in F.items()}; J=[]
for n,R in S.items():
    for k,r in R.items():
        y=np.asarray(r['y'],float)
        for s in (None,0.): z=y if s is None else noisy(y,s,7); J.append(((n,k,s),(z/abs(z).max()*.5).astype('float32'),16000))
pickle.dump(J,open(f'/root/cw/{TAG}.in','wb')); PY='/root/cw/.venv/bin/python'; D={}
for m in ('pasketti','adult'):
    subprocess.run([PY,'/root/cw/phones.py',f'/root/cw/{TAG}.in',f'/root/cw/{TAG}.{m}',m],check=True,capture_output=True)
    for (n,k,s),h,_ in pickle.load(open(f'/root/cw/{TAG}.{m}','rb'))['out']: D.setdefault((n,s),{}).setdefault(m,[]).append(per(norm([p for w in draw_v.words(TX[k]) for p in w[0]],1),norm(h)))
W={}
if CW:
    pickle.dump([j for j in J if j[0][2] is None],open(f'/root/cw/{TAG}.win','wb')); subprocess.run([PY,'/root/cw/cw.py',f'/root/cw/{TAG}.win',f'/root/cw/{TAG}.wout','turbo'],check=True,capture_output=True)
    for (n,k,s),t in pickle.load(open(f'/root/cw/{TAG}.wout','rb')):
        w=[]; [w.extend(FIX.get(u,u).split()) for u in re.sub(r"[^a-z0-9' ]",' ',t.lower().replace('’',"'")).split()]; T=TX[k].lower().split(); C=[u not in FUNC for u in T]; W.setdefault(n,[]).append((right_words(T,w,C),sum(C),right_words(T,w),len(T)))
e=lambda x:100*np.sum([sum(q[:3]) for q in x])/np.sum([q[3] for q in x])
for n in S: print(n.ljust(30),'clean %2.0f/%2.0f  0 dB %2.0f/%2.0f'%(e(D[(n,None)]['pasketti']),e(D[(n,None)]['adult']),e(D[(n,0.)]['pasketti']),e(D[(n,0.)]['adult'])),'words %d/%d, %d/%d'%tuple(np.sum(W[n],0)) if CW else '',flush=True)
