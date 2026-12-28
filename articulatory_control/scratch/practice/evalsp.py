import pickle,sys; sys.path.insert(0,'/root/prac'); V=pickle.load(open('/root/sp/dec.out','rb')); keys,V1=pickle.load(open('/root/prac/v1.pkl','rb')); ks=[k for k in keys if k[0]!='item']; import numpy as np
z=np.random.default_rng(0).normal(size=16000)*1e-3
W={'ours':{k:y for k,y in zip(keys,V1['ours'])},**{'SP '+n:v for n,v in V.items()}}
full={n:v for n,v in W.items() if all(k in v for k in ks)}; pickle.dump((ks,{n:[v[k] for k in ks] for n,v in full.items()}),open('/root/prac/vsp.pkl','wb')); fk=[('film',('picown',i)) for i in (0,1)]; pickle.dump((fk,{n:[v[k] for k in fk] for n,v in W.items()}),open('/root/prac/vspf.pkl','wb'))
