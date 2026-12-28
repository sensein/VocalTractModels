"""Same movements, lengths, and learned pitch; only the texture settings change. All versions of 4 sentences."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']
from control.speak import *; import control.speak as CS
VARS={'loss .4':dict(loss=.4),'ga -.02':dict(GA_=-.02),'wall_r .4':dict(wall_r=640.),'close .012':dict(close=.012),'rec .5':dict(rec=900.),'wide 2':dict(wide=2.)}
LC0,TA0=CS.LC,CS.TA; print(LC0,TA0) if __name__=='__main__' else 0
def job(a):
    n,k,r,f0=a; CS.TDPAR.clear(); v=dict(VARS[n]); CS.LC=v.pop('LC_',LC0); CS.TA=v.pop('TA_',TA0); dg=v.pop('GA_',0.); CS.TDPAR.update(v); T=len(r['K']['z']); 
    try: y,o=voice_it(r['K'],r['seg'],r['acc'],T,f0,speaker(),rounds=3,ga=folds(r['seg'],T)+dg)
    except Exception as e: print(n,k,e); return n,k,None
    return n,k,dict(raw=y,seg=r['seg'],acc=r['acc'],f0=f0)
if __name__=='__main__':
    from multiprocessing import get_context
    R=pickle.load(open('/root/prac/r100.pkl','rb')); P=pickle.load(open('/root/prac/rp.pkl','rb'))
    with get_context('spawn').Pool(4) as p: O=p.map(job,[(n,k,R[k],P[k]['f0']) for n in VARS for k in P],chunksize=1)
    pickle.dump([o for o in O if o[2]],open('/root/prac/tex5.pkl','wb'))
