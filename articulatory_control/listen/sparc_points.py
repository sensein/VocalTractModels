import pickle,numpy as np
P=pickle.load(open('/root/prac/points.pkl','rb')); E={k[1]:c for k,c,_ in pickle.load(open('/root/sp/filmwin.sp','rb'))}
def rs(v,n): t=(np.arange(n)+.5)*.02; a=np.arange(len(v))*.005; return np.stack([np.interp(t,a,x) for x in np.asarray(v).reshape(len(v),-1).T],1)
def fit(X,Y,l=1.): m,s=X.mean(0),X.std(0)+1e-6; Z=np.c_[(X-m)/s,np.ones(len(X))]; R=np.eye(Z.shape[1])*l; R[-1,-1]=0; B=np.linalg.solve(Z.T@Z+R,Z.T@Y); return lambda x:np.c_[(x-m)/s,np.ones(len(x))]@B
D=[(P[('film',('picown',i))],E[i]['ema'],E[i]['loudness'].ravel()[:len(E[i]['ema'])]) for i in (0,1)]; ok=[l>.15*np.percentile(l,95) for _,_,l in D]
cc=lambda a,b:np.array([np.corrcoef(a[:,k],b[:,k])[0,1] for k in range(a.shape[1])])
print('correlation of our points with the channels, learned on one sentence, tested on the other')
for ch,nm in ((0,'dorsum'),(2,'blade'),(4,'tip')):
    r=[]
    for n in range(4,24):
        c=[]
        for i in (0,1): j=1-i; f=fit(rs(D[i][0]['P'][:,n],len(D[i][1]))[ok[i]],D[i][1][ok[i]][:,ch:ch+2]); c.append(cc(f(rs(D[j][0]['P'][:,n],len(D[j][1])))[ok[j]],D[j][1][ok[j]][:,ch:ch+2]))
        r.append((n,np.mean(c,0).round(2).tolist()))
    print(nm,sorted(r,key=lambda q:-sum(q[1]))[:4])
for ch,nm in ((6,'incisor'),(8,'upper lip'),(10,'lower lip')):
    c=[]
    for i in (0,1): j=1-i; g=lambda q,n:rs(np.c_[q['j'],q['lips']] if ch>6 else q['j'],n); f=fit(g(D[i][0],len(D[i][1]))[ok[i]],D[i][1][ok[i]][:,ch:ch+2]); c.append(cc(f(g(D[j][0],len(D[j][1])))[ok[j]],D[j][1][ok[j]][:,ch:ch+2]))
    print(nm,np.mean(c,0).round(2))
