import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
import pickle,numpy as np,torch; torch.manual_seed(0); torch.set_num_threads(2)
R=pickle.load(open('/root/prac/inputs.pkl','rb')); keys,_,E=pickle.load(open('/root/sp/re1.pkl','rb')); E=dict(zip(keys,E['ours'])); X=[];Y=[];K=[]
def rs(v,n): t=(np.arange(n)+.5)*.02; a=np.arange(len(v))*.005; return np.stack([np.interp(t,a,x) for x in np.asarray(v,float).reshape(len(v),-1).T],1)
for k,n,q in R:
    e=E[(k,n)]; N=len(e['ema']); s=np.c_[np.log(np.maximum(q['A'],.01)),q['L'].sum(1),np.log(q['ga']),q['vel'],q['ps']/8,q['f0'][:len(q['A'])] if len(q['f0'])>=len(q['A']) else np.r_[q['f0'],np.full(len(q['A'])-len(q['f0']),q['f0'][-1])]]; s=rs(s,N); X.append(s); Y.append(np.c_[e['ema'],np.log(e['loudness'].reshape(-1)[:N]+.02) if len(e['loudness'].reshape(-1))>=N else 0]); K.append((k,n))
m,sd=np.concatenate(X).mean(0),np.concatenate(X).std(0)+1e-3; my,sy=np.concatenate(Y).mean(0),np.concatenate(Y).std(0)
C=6
def ctx(s): s=(s-m)/sd; p=np.pad(s,((C,C),(0,0)),mode='edge'); return np.stack([p[i:i+2*C+1].T for i in range(len(s))]).astype('float32')          # frames, channels, time
class Net(torch.nn.Module):
    def __init__(s,ch): super().__init__(); s.f=torch.nn.Sequential(torch.nn.Conv1d(ch,96,3),torch.nn.GELU(),torch.nn.Dropout(.2),torch.nn.Conv1d(96,96,5),torch.nn.GELU(),torch.nn.Flatten(),torch.nn.Dropout(.2),torch.nn.Linear(96*(2*C+1-6),128),torch.nn.GELU(),torch.nn.Linear(128,13))
    def forward(s,x): return s.f(x)
Xc=[ctx(x) for x in X]; Yc=[((y-my)/sy).astype('float32') for y in Y]; base=lambda k:(k[1][1] if k[0]=='film' else k); G=sorted(set(map(str,[base(k) if k[0]=='film' else k for k in K]))); fold={g:i%6 for i,g in enumerate(G)}; F=[fold[str(base(k) if k[0]=='film' else k)] for k in K]; P=[None]*len(K)
for f in range(6):
    tr=[i for i in range(len(K)) if F[i]!=f]; te=[i for i in range(len(K)) if F[i]==f]; A=torch.tensor(np.concatenate([Xc[i] for i in tr])); B=torch.tensor(np.concatenate([Yc[i] for i in tr])); out=0
    for sd_ in range(3):
        torch.manual_seed(sd_); net=Net(A.shape[1]); op=torch.optim.AdamW(net.parameters(),1e-3,weight_decay=.02); n=len(A); ep=25
        sch=torch.optim.lr_scheduler.OneCycleLR(op,3e-3,total_steps=ep*(n//64))
        for e in range(ep):
            pm=torch.randperm(n)
            for b in range(n//64): i=pm[b*64:b*64+64]; l=((net(A[i]+.05*torch.randn_like(A[i]))-B[i])**2).mean(); op.zero_grad(); l.backward(); op.step(); sch.step()
        net.eval()
        with torch.no_grad():
            for i in te: P[i]=(0 if P[i] is None else P[i])+net(torch.tensor(Xc[i])).numpy()/3
a=np.concatenate(P); b=np.concatenate(Yc); print('correlation, left out',np.array([np.corrcoef(a[:,j],b[:,j])[0,1] for j in range(13)]).round(2)); pickle.dump((K,[p*sy+my for p in P]),open('/root/sp/state.pkl','wb'))
