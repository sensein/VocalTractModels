"""Same movements, lengths, and learned pitch; only the texture settings change. All versions of 4 sentences."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']
from control.speak import *; import control.speak as CS
VARS={'asp 0':dict(asp=0.),'fric 0':dict(fric=0.),'no noise':dict(asp=0.,fric=0.),'zip .03':dict(zip=.03),'bite 0':dict(bite=0.),'hold 1':dict(hold=1.)}
def job(a):
    n,k,r,f0=a; CS.TDPAR.clear(); CS.TDPAR.update(VARS[n]); T=len(r['K']['z']); y,o=voice_it(r['K'],r['seg'],r['acc'],T,f0,speaker(),rounds=3); return n,k,dict(raw=y,seg=r['seg'],acc=r['acc'],f0=f0)
if __name__=='__main__':
    from multiprocessing import get_context
    R=pickle.load(open('/root/prac/r100.pkl','rb')); P=pickle.load(open('/root/prac/rp.pkl','rb'))
    with get_context('spawn').Pool(4) as p: O=p.map(job,[(n,k,R[k],P[k]['f0']) for n in VARS for k in P],chunksize=1)
    pickle.dump(O,open('/root/prac/tex2.pkl','wb'))
