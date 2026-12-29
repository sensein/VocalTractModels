"""From the synthetic voice's channels to Ken's: the same sound in both, offset and scale for each channel, or a full affine map held near it. Tested on sounds left out."""
import sys; sys.path.insert(0,'/root/ac'); import pickle,numpy as np,glob; from scipy import ndimage
S=pickle.load(open('/root/prac/filmseg.pkl','rb')); FW=[c for _,c,_ in pickle.load(open('/root/sp/filmwin.sp','rb'))]; nm='TDx TDy TBx TBy TTx TTy LIx LIy ULx ULy LLx LLy'.split()
M={'ɔ':'ɑ','l':'l'}
def at(e,a,b,per): t=np.arange(a+.25*(b-a),b-.25*(b-a)+1e-6,.005); i=np.clip(t*per-.5,0,len(e)-1); return np.stack([np.interp(i,np.arange(len(e)),c) for c in e.T],1).mean(0)
KEN=[]
for j in (0,1):
    seg=[s for s in S[j]]
    for n,(p,a,b) in enumerate(seg):
        if p.endswith('+'): continue
        nb=lambda q:M.get(q.rstrip('+'),q.rstrip('+')); KEN.append((nb(p),nb(seg[n-1][0]) if n else '#',at(FW[j]['ema'],a,b,50)))
nat=np.mean([c['ema'].mean(0) for k,c in pickle.load(open('/root/sp/ran.out','rb')) if k[1]%2==0],0)          # am_michael
KOK=[]
for f in glob.glob('/root/prac/shards/*.pkl'):
    for q in pickle.load(open(f,'rb')):
        if q['v']!='am_michael': continue
        ph=[p for w in q['words'] for p in w[0]]
        for n,p in enumerate(ph): KOK.append((p,ph[n-1] if n else '#',at(q['m'][:,:12],q['ed'][n],q['ed'][n+1],100)+nat))
by={}; [by.setdefault(p,[]).append(x) for p,_,x in KOK]; P={p:np.mean(v,0) for p,v in by.items()}
kp={}; [kp.setdefault(p,[]).append(x) for p,_,x in KEN]; ph=[p for p in kp if p in P]; X=np.array([P[p] for p in ph]); Y=np.array([np.mean(kp[p],0) for p in ph]); W=np.array([len(kp[p]) for p in ph],float); print(len(ph),'sounds in both,',int(W.sum()),'of Ken')
def fit(X,Y,W,kind,l=6.):
    w=W/W.sum(); mx,my=w@X,w@Y
    if kind=='none': return np.eye(12),np.zeros(12)
    if kind=='offset': return np.eye(12),my-mx
    s=((X-mx)*(Y-my)*w[:,None]).sum(0); v=((X-mx)**2*w[:,None]).sum(0); g=(s+.15*v.mean())/(v+.15*v.mean())          # scale, held near 1
    if kind=='scale': return np.diag(g),my-mx*g
    A=np.diag(g); R=(Y-my)-(X-mx)@A; D=np.linalg.solve((X-mx).T@((X-mx)*W[:,None])+l*np.eye(12),(X-mx).T@(R*W[:,None])); A=A+D; return A,my-mx@A
if __name__=='__main__':
    for k in ('none','offset','scale','affine'):
        e=[];
        for i in range(len(ph)): t=np.arange(len(ph))!=i; A,b=fit(X[t],Y[t],W[t],k); e.append((X[i]@A+b-Y[i]))
        e=np.array(e); print(k.ljust(8),'error on a sound left out %.2f'%np.sqrt((W@(e**2)).mean()/W.sum()),' channels',np.sqrt(W@(e**2)/W.sum()).round(2).tolist())
    A,b=fit(X,Y,W,'scale'); print(nm); print('scale',np.diag(A).round(2).tolist(),'offset at mean',(Y-X).mean(0).round(2).tolist()); pickle.dump({k:fit(X,Y,W,k) for k in ('none','offset','scale','affine')}|{'nat':nat},open('/root/prac/kenmap.pkl','wb'))
