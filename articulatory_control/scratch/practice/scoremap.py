import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); A=sys.argv[1:]; sys.argv=['x','none']
import pickle,json,numpy as np,draw_v; from film.phone_score import *; TX=json.load(open('/root/prac/sentences.json')); D={}
for f in A:
    for (n,k,s),h,_ in pickle.load(open(f,'rb'))['out']: D.setdefault(n,[]).append(per(norm([p for w in draw_v.words(TX[k]) for p in w[0]],1),norm(h)))
for n,x in D.items(): print(n.ljust(34),'%.0f%%'%(100*np.sum([sum(q[:3]) for q in x])/np.sum([q[3] for q in x])),len(x))
