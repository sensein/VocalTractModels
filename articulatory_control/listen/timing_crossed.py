"""Durations chosen by the controller, movements planned the older way (one target per sound at a given time), and the other way round is not possible. Env SRC, OUTF."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
from control.choose_time import *; SRC_=pickle.load(open(os.environ['SRC'],'rb')); OUTFILE_=os.environ['OUTF']; REL_=os.environ.get('REL')
def job(k):
    T_,_=learn(); r=SRC_[k]; seg=list(r['seg'])
    if REL_:          # weak stops get the short release that the rule table gives them, taken from the next sound
        s=[]
        for i,(p,a,b) in enumerate(seg):
            nx=seg[i+1][0] if i+1<len(seg) else '#'
            if s and s[-1][0]=='*': a=s.pop()[2]
            s.append((p,a,b))
            if p in 'ptk' and not nx.endswith('+') and nx in VOW and seg[i+1][2]-seg[i+1][1]>.05: s+= [(p+'+',b,b+.02),('*',0,b+.02)]
        seg=[x for x in s if x[0]!='*']
    T=int(np.ceil((seg[-1][2]+.25)/DT/50)*50); y,K,o=say_new(seg,r['acc'],T,T_,commands0(T_),speaker(),trials=0,log=lambda *a:None); return k,dict(y=finish(y),seg=seg,acc=r['acc'],err=o['err'][-1])
if __name__=='__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(4) as p: pickle.dump(dict(p.map(job,list(SRC_),chunksize=1)),open(OUTFILE_,'wb'))
