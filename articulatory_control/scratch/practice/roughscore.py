"""Scores and SPARC readings of the unsmoothed versions."""
import sys; sys.path[:0]=['/root/ac','/root/prac']; sys.argv=['x','none']; import pickle,subprocess,numpy as np; from film.phone_score import *; from film.sentences import SEG; from scipy.io import wavfile
O=pickle.load(open('/root/sp/swapfilm.pkl','rb')); N={}; S=[]; J0={k:x for k,x,*_ in pickle.load(open('/root/sp/st3.in','rb'))}; T0=[(47.005,46.935),(52.1,52.03)]
for i in (0,1):
    F=pickle.load(open(f'/root/prac/rough_frames_{i}.pkl','rb')); G=pickle.load(open(f'/root/prac/rough_fit_{i}_0_1.pkl','rb')); q={'smoothed fit (file 6)':J0[('picown',i)],**{k:v['y'] for k,v in F.items()},'unsmoothed fit':G['fit']['y']}
    for n,y in q.items():
        y=np.asarray(y,float); S.append(((n,i),y.astype('float32'),16000)); d=T0[i][0]-T0[i][1]; a=int(d*16000); L=len(O[(('film',i),'original')]); N[(('film',i),n)]=y[a:a+L]
pickle.dump(S,open('/root/sp/rough.in','wb')); pickle.dump(N,open('/root/sp/rough.pkl','wb')); N={**{k:v for k,v in O.items() if k[1]=='original'},**N}; J=[(k,(y/abs(y).max()*.5).astype('float32'),16000) for k,y in N.items()]; pickle.dump(J,open('/root/cw/ro.in','wb')); D={}
P={m:subprocess.Popen(['/root/cw/.venv/bin/python','/root/cw/phones.py','/root/cw/ro.in',f'/root/cw/ro.{m}',m],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL) for m in ('pasketti','adult')}
for m in P:
    assert P[m].wait()==0
    for (f,n),h,_ in pickle.load(open(f'/root/cw/ro.{m}','rb'))['out']: D.setdefault(n,{}).setdefault(m,[]).append(per(norm([p for p,*_ in SEG[f[1]] if not p.endswith('+')],1),norm(h)))
e=lambda x:100*np.sum([sum(q[:3]) for q in x])/np.sum([q[3] for q in x]); [print(n.ljust(42),'%2.0f/%2.0f'%(e(v['pasketti']),e(v['adult'])),[int(100*sum(q[:3])/q[3]) for q in v['pasketti']+v['adult']]) for n,v in D.items()]
