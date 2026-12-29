from compare import *; import json
R=pickle.load(open('/root/prac/inputs.pkl','rb')); W=['ours','VTsynth','VTsynth, our folds']; from multiprocessing import get_context
if __name__=='__main__':
    J=[(q,w) for w in W for _,_,q in R]
    with get_context('spawn').Pool(4) as p: Y=p.map(case,J,chunksize=2)
    N=len(R); V={w:Y[i*N:(i+1)*N] for i,w in enumerate(W)}; print({w:[bool(np.isfinite(y).all()) for y in v].count(False) for w,v in V.items()}); base=V['ours']
    for w in W[1:]: V[w]=match(V[w],base)
    keys=[(k,n) for k,n,_ in R]; pickle.dump((keys,V),open('/root/prac/v1.pkl','wb'))
