from compare import *
B=dict(fs=16000,wallrad=1)
sweep({'ours':('ours',{}),'VT before':('v',{}),**{f'VT fixed, noise {n:g}':('v',dict(B,noise=n)) for n in (5e-8,2e-7,6e-7)},'fixed 2e-7, no wall sound':('v',dict(fs=16000,noise=2e-7))},'/root/prac/v3.pkl',kinds=('prac','film'))
import pickle; k,V=pickle.load(open('/root/prac/v3.pkl','rb')); pickle.dump({n:{q[1]:dict(y=y,seg=[]) for q,y in zip(k,v) if q[0]=='prac'} for n,v in V.items()},open('/root/prac/v3p.pkl','wb'))
for n,v in V.items(): pickle.dump({q[1]:dict(y=y,seg=[]) for q,y in zip(k,v) if q[0]=='prac'},open('/root/prac/v3_%s.pkl'%n.replace(' ','_').replace(',',''),'wb'))
