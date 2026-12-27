"""Maps from the model's points to SPARC's twelve channels. Each sentence is left out of its own training, at every pace. spmap.py part"""
import sys,pickle,numpy as np,torch; PART=sys.argv[1]; torch.set_num_threads(1); X_=pickle.load(open('/root/prac/spx.pkl','rb')); E={k:c for k,c in pickle.load(open('/root/sp/map.out','rb'))}
def rs(v,n): t=(np.arange(n)+.5)*.02; v=np.asarray(v,float).reshape(len(v),-1); a=np.arange(len(v))*.005; return np.stack([np.interp(t,a,x) for x in v.T],1)
FE=dict(points=lambda q:np.c_[q['P'][:,2:26].reshape(len(q['P']),-1),q['j'],q['lips']],larynxheight=lambda q:q['lh'],velum=lambda q:q['ve'],glottis=lambda q:np.log(np.maximum(q['ga'],.005)),breath=lambda q:q['ps']/8,airway=lambda q:np.c_[np.log(np.maximum(q['A'],.01)),q['L'].sum(1)])
Y=[];S=[];N=[];Q=[];W=[]
for n,s,q in X_:
    e=E[n]['ema']; l=E[n]['loudness'].ravel(); m=min(len(e),len(l)); Y.append(e[:m]); S.append(s); N.append(n); Q.append(q); W.append(l[:m]>.1*np.percentile(l,95))
names=sorted(set(S)); fold={s:i%4 for i,s in enumerate(names)}; F=np.array([fold[s] for s in S]); my,sy=np.concatenate(Y).mean(0),np.concatenate(Y).std(0)
def feats(kinds,shift=None): return [np.concatenate([rs(FE[k](q),len(y)) for k in kinds],1) for q,y in zip(Q,Y)]
cc=lambda P:np.array([np.corrcoef(np.concatenate([p[w][:,j] for p,w in zip(P,W)]),np.concatenate([y[w][:,j] for y,w in zip(Y,W)]))[0,1] for j in range(12)])
def ridge(X,l=3.):
    P=[None]*len(X)
    for f in range(4):
        A=np.concatenate([X[i][W[i]] for i in range(len(X)) if F[i]!=f]); B=np.concatenate([Y[i][W[i]] for i in range(len(X)) if F[i]!=f]); m,s=A.mean(0),A.std(0)+1e-3; Z=np.c_[(A-m)/s,np.ones(len(A))]; R=np.eye(Z.shape[1])*l; R[-1,-1]=0; M=np.linalg.solve(Z.T@Z+R,Z.T@B)
        for i in range(len(X)):
            if F[i]==f: P[i]=np.c_[(X[i]-m)/s,np.ones(len(X[i]))]@M
    return P
def similar():
    """Shift, turn, and one scale for each articulator, from the best single point of ours (chosen on the training sentences)."""
    P=[np.zeros_like(y) for y in Y]; pts=[rs(q['P'].reshape(len(q['P']),-1),len(y)).reshape(len(y),-1,2) for q,y in zip(Q,Y)]
    for ch in (0,2,4):
        for f in range(4):
            tr=[i for i in range(len(Y)) if F[i]!=f]; B=np.concatenate([Y[i][W[i]][:,ch:ch+2] for i in tr]); b=(B-B.mean(0))@[1,1j]; best=None
            for n in range(2,pts[0].shape[1]):
                A=np.concatenate([pts[i][W[i]][:,n] for i in tr]); a=(A-A.mean(0))@[1,1j]
                for conj in (0,1): u=a.conj() if conj else a; c=(u.conj()@b)/(u.conj()@u); e=np.mean(abs(b-c*u)**2); best=(e,n,conj,c,A.mean(0),B.mean(0)) if best is None or e<best[0] else best
            _,n,conj,c,ma,mb=best
            for i in range(len(Y)):
                if F[i]==f: u=(pts[i][:,n]-ma)@[1,1j]; u=c*(u.conj() if conj else u); P[i][:,ch]=u.real+mb[0]; P[i][:,ch+1]=u.imag+mb[1]
    J=[np.c_[rs(q['j'],len(y)),rs(q['lips'],len(y))] for q,y in zip(Q,Y)]; r=ridge(J)
    for p,x in zip(P,r): p[:,6:]=x[:,6:]
    return P
class Net(torch.nn.Module):
    def __init__(s,d,o=12,C=5): super().__init__(); s.i=torch.nn.Conv1d(d,64,1); s.f=torch.nn.Sequential(torch.nn.Conv1d(64,64,5,padding=2),torch.nn.GELU(),torch.nn.Dropout(.2),torch.nn.Conv1d(64,64,7,padding=3),torch.nn.GELU(),torch.nn.Dropout(.2),torch.nn.Conv1d(64,o,1)); s.l=torch.nn.Conv1d(d,o,1)
    def forward(s,x): return s.f(s.i(x))+s.l(x)
def net(X,seeds=2,ep=150,keep=False):
    P=[0]*len(X); M=[]
    for f in range(4):
        tr=[i for i in range(len(X)) if F[i]!=f]; A=np.concatenate([X[i] for i in tr]); m,s=A.mean(0),A.std(0)+1e-3; Z=[torch.tensor(((x-m)/s).T[None].astype('float32')) for x in X]; T=[torch.tensor(((y-my)/sy).T[None].astype('float32')) for y in Y]; w=[torch.tensor((.1+.9*v).astype('float32'))[None,None] for v in W]
        for sd in range(seeds):
            torch.manual_seed(sd); n=Net(X[0].shape[1]); op=torch.optim.AdamW(n.parameters(),2e-3,weight_decay=.05); sch=torch.optim.lr_scheduler.OneCycleLR(op,4e-3,total_steps=ep*(len(tr)//4+1)); rng=np.random.default_rng(sd)
            for e in range(ep):
                pm=rng.permutation(tr)
                for b in range(0,len(pm),4): l=sum(((n(Z[i]+.05*torch.randn_like(Z[i]))-T[i])**2*w[i]).sum() for i in pm[b:b+4])/sum(12*w[i].sum() for i in pm[b:b+4]); op.zero_grad(); l.backward(); op.step(); 
                if sch.last_epoch+len(range(0,len(pm),4))<sch.total_steps: [sch.step() for _ in range(0,len(pm),4)]
            n.eval()
            with torch.no_grad():
                for i in range(len(X)):
                    if F[i]==f: P[i]=P[i]+n(Z[i])[0].T.numpy()/seeds*sy+my/seeds
            M.append((f,n.state_dict(),m,s))
    return (P,M) if keep else P
KIND={'points':['points'],'velum':['points','velum'],'larynx':['points','velum','glottis','larynxheight'],'breath':['points','velum','glottis','larynxheight','breath'],'airway':['points','velum','glottis','larynxheight','breath','airway'],'airway only':['airway'],'airway, no points':['velum','glottis','larynxheight','breath','airway']}
if __name__=='__main__':
    O={}
    if PART=='simple': O['shift, turn, scale']=similar(); O['linear, points']=ridge(feats(KIND['points'])); O['linear, all']=ridge(feats(KIND['airway']))
    else:
        for k in PART.split('+'): O['net, '+k]=net(feats(KIND[k]))
    for k,P in O.items(): c=cc(P); print(k.ljust(26),'mean %.2f'%c.mean(),c.round(2).tolist(),flush=True)
    pickle.dump((N,S,O),open(f'/root/prac/spmap_{PART}.pkl','wb'))
