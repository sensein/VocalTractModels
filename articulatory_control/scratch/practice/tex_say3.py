"""Same movements, lengths, and learned pitch; only the texture settings change. All versions of 4 sentences."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']
from control.speak import *; import control.speak as CS
VARS={'asp .4':dict(asp=1.8e-8),'asp .4 puff .05':dict(asp=1.8e-8,puff=.05),'asp .4 puff .15':dict(asp=1.8e-8,puff=.15),'asp .2 puff .1 vary':dict(asp=.9e-8,puff=.1,vary=1.),'loss 2 asp .4':dict(asp=1.8e-8,loss=2.)}
def job(a):
    n,k,r,f0=a; CS.TDPAR.clear(); CS.TDPAR.update(VARS[n]); T=len(r['K']['z']); y,o=voice_it(r['K'],r['seg'],r['acc'],T,f0,speaker(),rounds=3); return n,k,dict(raw=y,seg=r['seg'],acc=r['acc'],f0=f0)
if __name__=='__main__':
    from multiprocessing import get_context
    R=pickle.load(open('/root/prac/r100.pkl','rb')); P=pickle.load(open('/root/prac/rp.pkl','rb'))
    with get_context('spawn').Pool(4) as p: O=p.map(job,[(n,k,R[k],P[k]['f0']) for n in VARS for k in P],chunksize=1)
    pickle.dump(O,open('/root/prac/tex3.pkl','wb'))
