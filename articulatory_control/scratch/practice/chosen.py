import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
from control.choose_time import *; import draw_v; ST_={}; W0_=json.loads(os.environ.get('W0','{}')); OUTFILE_=os.environ['OUTF']; TXT_=json.load(open('/root/prac/sentences.json'))
def job(k):
    if not ST_: T_,_=learn(); ST_.update(T=T_,U=commands0(T_),g=speaker())
    y,K,o=say_chosen(draw_v.words(TXT_[k]),ST_['T'],ST_['U'],ST_['g'],W0_,log=lambda *a:None); return k,dict(y=y,seg=K['seg'],acc=K['acc'],err=o['err'],K={a:b for a,b in K.items() if a!='q'},q=jax.tree.map(np.array,K['q']),inp={a:o[a] for a in ('A','ps','c')})
if __name__=='__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(4) as p: R=dict(p.map(job,list(TXT_),chunksize=1))
    pickle.dump(R,open(OUTFILE_,'wb')); print('length',np.mean([r['seg'][-1][2]-r['seg'][0][1] for r in R.values()]).round(2),'formants heard off by',np.mean([r['err'][-1] for r in R.values()],0).round(1),'before',np.mean([r['err'][0] for r in R.values()],0).round(1)); [print(k,TXT_[k],' '.join(f'{p}:{1000*(b-a):.0f}' for p,a,b in r['seg'])) for k,r in R.items()]
