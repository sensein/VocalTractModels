"""score2.py file.pkl: phone errors of {name:[s1,s2]} on the film's sentences"""
import sys; sys.path[:0]=['/root/ac']; F=sys.argv[1]; sys.argv=['x','none']; import pickle,subprocess,numpy as np; from film.phone_score import *; from film.sentences import SEG; import os
O=pickle.load(open(F,'rb')); T=os.path.basename(F)[:-4]; J=[((n,i),(np.asarray(y)/abs(np.asarray(y)).max()*.5).astype('float32'),16000) for n,v in O.items() for i,y in enumerate(v)]; pickle.dump(J,open(f'/root/cw/{T}.in','wb')); D={}
P={m:subprocess.Popen(['/root/cw/.venv/bin/python','/root/cw/phones.py',f'/root/cw/{T}.in',f'/root/cw/{T}.{m}',m],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL) for m in ('pasketti','adult')}
for m in P:
    assert P[m].wait()==0
    for (n,i),h,_ in pickle.load(open(f'/root/cw/{T}.{m}','rb'))['out']: D.setdefault(n,{}).setdefault(m,[]).append(per(norm([p for p,*_ in SEG[i] if not p.endswith('+')],1),norm(h)))
e=lambda x:100*np.sum([sum(q[:3]) for q in x])/np.sum([q[3] for q in x]); [print(n.ljust(42),'%2.0f/%2.0f'%(e(v['pasketti']),e(v['adult'])),flush=True) for n,v in D.items()]
