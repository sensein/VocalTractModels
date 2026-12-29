"""New fit of the weights on corrected lengths. Coordinate search, warm start, one evaluation per trial, saved as it goes. Env NT, GRID, W0."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); exec(open('/root/prac/edges.py').read().split("\nif __name__==")[0])
def onec(a): i,W=a; r,d,m,J=one((i,W)); r,d=fixed(KK[i],words_(KK[i])); return r,d,m,J
if __name__=='__main__':
    from multiprocessing import get_context
    import time; P=get_context('spawn').Pool(4); LOG=open('/root/prac/fitc.log','a'); W=json.loads(os.environ['W0'])
    def ev(W): t=time.time(); R=P.map(onec,[(i,W) for i in TUNE],chunksize=1); s=scores(R); print(json.dumps(W),{k:round(v,3) for k,v in s.items()},round(time.time()-t),'s',file=LOG,flush=True); return s,R
    best=ev(W); pickle.dump((W,best),open('/root/prac/fitc.pkl','wb'))
    for name,vals in json.loads(os.environ['GRID']):
        for v in vals:
            t=ev({**W,name:v})
            if t[0]['rms']<best[0]['rms']: best=t; W={**W,name:v}; pickle.dump((W,best),open('/root/prac/fitc.pkl','wb'))
    print('best',json.dumps(W),best[0],file=LOG,flush=True)
