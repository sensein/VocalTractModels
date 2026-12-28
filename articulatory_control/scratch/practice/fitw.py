"""Weights against TTS lengths. fitw.py: coordinate search, logs each trial."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
from control.choose_time import *; import ttsdur; KK=pickle.load(open('/root/tts/kk.pkl','rb')); ST_={}
TUNE=[i for i in range(0,120) if sum(len(w[1]) for w in KK[i]['words'])<=17][:int(os.environ.get('NT','8'))]
def words_(q): return [(p,next((j for j,x in enumerate(p) if x in VOW and x!='ə' and not(w=='beside' and x=='i')),None),c) for w,p,c in q['words']]
def lens(seg): o=[]; [o.append(b-a) if not p.endswith('+') else o.__setitem__(-1,o[-1]+b-a) for p,a,b in seg]; return np.array(o)
def one(a):
    i,W=a
    if not ST_: T_,_=learn(); ST_.update(T=T_,U=commands0(T_),g=speaker())
    q=KK[i]; w=words_(q); f=f'/tmp/warm_{i}.pkl'; q0=pickle.load(open(f,'rb')) if os.path.exists(f) and os.environ.get('WARM') else None; K=plan(w,ST_['T'],ST_['U'],ST_['g'],W,q0=None if q0 is None else jax.tree.map(f4,q0),n=350 if q0 is None else 130,lr=.05 if q0 is None else .03); pickle.dump(jax.tree.map(np.array,K['q']),open(f,'wb')) if q0 is None else 0; r,d=ttsdur.matched(q,w); m=lens(K['seg']); return r,d,m,K['J']
def score(R):
    d=np.concatenate([x[1] for x in R]); m=np.concatenate([x[2] for x in R]); r=sum([x[0] for x in R],[]); ok=~np.isnan(d); c=np.corrcoef(np.log(d[ok]),np.log(m[ok]))[0,1]; k=np.log(m[ok]/d[ok]); return dict(corr=round(c,3),rms=round(float(np.sqrt((k**2).mean())),3),bias=round(float(k.mean()),3),within=round(float(k.std()),3),dropped=int((m<.025).sum()),n=len(m))
if __name__=='__main__':
    from multiprocessing import get_context
    W=json.loads(os.environ.get('W0','{}')); P=get_context('spawn').Pool(4); LOG=open('/root/prac/fitw.log','a')
    def ev(W): R=P.map(one,[(i,W) for i in TUNE],chunksize=1); s=score(R); print(W,s,file=LOG,flush=True); return s,R
    best=ev(W); 
    if os.environ.get('GRID'):
        for step in json.loads(os.environ['GRID']): 
            for v in step[1]:
                t=ev({**W,step[0]:v}); 
                if t[0]['rms']<best[0]['rms']: best=t; W={**W,step[0]:v}
    print('best',W,best[0],file=LOG,flush=True); pickle.dump((W,best),open('/root/prac/fitw.pkl','wb'))
