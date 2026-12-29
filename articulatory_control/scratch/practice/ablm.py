import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); A_=sys.argv[1] if len(sys.argv)>1 else '/root/sp/abl.pkl'; import pickle,numpy as np; from masked import data as MD
O=pickle.load(open(A_,'rb')); C={k:MD.cochleagram(y) for k,y in O.items()}
def sharp(h):          # 1 ms steps x 48 bands (log): how fast the level of the upper bands rises and falls in 10 ms, and how deep the dips are
    u=np.log(np.exp(h[:,24:]).mean(1)); u=np.convolve(u,np.ones(3)/3,'same'); d=20/np.log(10)*(u[10:]-u[:-10]); return np.percentile(d,98),-np.percentile(d,2),20/np.log(10)*(np.percentile(u,90)-np.percentile(u,10))
names=[]; [names.append(k[1]) for k in O if k[1] not in names]
for g in ('film','voice'):
    print(g.ljust(32),'distance dB | rise fall range (upper bands)')
    for nm in names:
        K=[k for k in O if k[0][0]==g and k[1]==nm]
        if not K: continue
        D=[]
        for k in K: a,b=C[(k[0],'original')],C[k]; n=min(len(a),len(b))//10*10; D.append(20/np.log(10)*abs(a[:n].reshape(-1,10,48).mean(1)-b[:n].reshape(-1,10,48).mean(1)).mean())
        print(nm.ljust(32),'%.2f |'%np.mean(D),' '.join('%.1f'%x for x in np.mean([sharp(C[k]) for k in K],0)))
