import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); import os; PACE_,SPEEDUP_=map(float,os.environ['RS'].split(',')); OUTFILE_=os.environ['OUTF']; sys.argv=['x','none']
import os; os.environ['SMOOTH']=str(.05*SPEEDUP_**2)          # quicker commands cost less
from control.speak import *; import control.speak as CS_, json, film.say as SAY; sys.argv=['x','none']
for k in SAY.RATE: SAY.RATE[k]/=SPEEDUP_
TX=json.load(open('/root/prac/sentences.json')); import draw_v
def job(k):
    T_,_=learn(); W=draw_v.words(TX[k]); seg,acc=timing(W,rate=PACE_); T=int(np.ceil((seg[-1][2]+.25)/DT/50)*50); y,K,o=say_new(seg,acc,T,T_,commands0(T_),speaker(),trials=0,log=lambda *a:None); return k,dict(y=finish(y),seg=seg,acc=acc,err=o['err'][-1],K=K)
if __name__=='__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(4) as p: R=dict(p.map(job,list(TX),chunksize=1))
    pickle.dump(R,open(OUTFILE_,'wb')); print(PACE_,SPEEDUP_,'mean length',np.mean([r['seg'][-1][2]-.12 for r in R.values()]).round(2),'formant error',np.mean([r['err'] for r in R.values()],0).round(1))
