"""Last test of the refitted weights: 16 sentences not used before, corrected lengths. Saves after each sentence."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); exec(open('/root/prac/edges.py').read().split("\nif __name__==")[0])
HELD=[i for i in range(120,220) if sum(len(w[1]) for w in KK[i]['words'])<=17][16:32]
def onec(a): i,W=a; r,d,m,J=one((i,W)); r,d=fixed(KK[i],words_(KK[i])); return r,d,m,J
if __name__=='__main__':
    from multiprocessing import get_context
    W=json.loads(os.environ['W0']); R=[]
    with get_context('spawn').Pool(4) as p:
        for r in p.imap(onec,[(i,W) for i in HELD],chunksize=1): R.append(r); pickle.dump((HELD,W,R),open('/root/prac/held2.pkl','wb'))
    print('controller',W,scores(R)); T={}
    for rate in (1.,.85): T[rate]=[(*fixed(KK[i],words_(KK[i])),lens(timing(words_(KK[i]),rate=rate)[0]),0) for i in HELD]; print('rule table',rate,scores(T[rate]))
    c=lambda b,z:(lambda x,y,ok:np.corrcoef(np.log(x[ok]),np.log(np.maximum(y[ok],.01)))[0,1])(*(lambda x,y:(x,y,~np.isnan(x)))(np.concatenate([q[0] for q in b]),np.concatenate([q[z] for q in b]))); B=[(r[1],r[2],t[2]) for r,t in zip(R,T[.85])]; rng=np.random.default_rng(0); print('controller minus table',np.percentile([(lambda b:c(b,1)-c(b,2))([B[j] for j in rng.integers(0,16,16)]) for _ in range(2000)],[2.5,50,97.5]).round(2))
