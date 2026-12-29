"""Lengths of the sounds of a sentence by masked prediction with flow matching: any part may be known (a length, the pace), the rest is filled in together."""
import sys; ARG=sys.argv[1:]; sys.argv=['x']; sys.path.insert(0,'/root/prac'); import masknet as MN; from masknet import *; import gennet3 as G
class LNet(nn.Module):
    def __init__(s,np_,d=128,h=4,n=3): super().__init__(); s.d=d; s.h=h; s.p=nn.Linear(np_,d); s.x=nn.Linear(2,d); s.v=nn.Embedding(2,d); s.g=nn.Linear(2,d); s.t=nn.Sequential(nn.Linear(33,d),nn.GELU(),nn.Linear(d,d)); s.b=nn.ModuleList([Block(d,h) for _ in range(n)]); s.dr=nn.Dropout(.1); s.o=nn.Linear(d,1); nn.init.zeros_(s.o.weight); nn.init.zeros_(s.o.bias)
    def forward(s,p,x,hid,v,t,g):          # g: pace of the sentence and whether it is known
        f=2**torch.linspace(0,8,16)*np.pi/8; c=s.t(torch.cat([torch.sin(t[:,None]*f),torch.cos(t[:,None]*f),t[:,None]],1))+s.v(v)+s.g(g); z=s.dr(s.p(p)+s.x(torch.stack([x,hid],-1))); T=z.shape[1]; q=s.d//s.h//2; a=torch.arange(T)[:,None]*300.**(-torch.arange(q)/q); cs=(torch.cos(a),torch.sin(a))
        for b in s.b: z=b(z,c,cs)
        return s.o(z)[...,0]
def prep(D):
    for q in D: q['f']=G.feats(q['w']); q['l']=np.log(np.maximum(q['d'],.015)).astype('float32')
    tr=[q for q in D if q['key'] is None]; a=np.concatenate([q['l'] for q in tr]); g=np.array([q['l'].mean() for q in tr]); return a.mean(),a.std(),g.mean(),g.std()
def train_len(D,st,steps=2500,B=24,T=24,seed=0):
    torch.manual_seed(seed); rng=np.random.default_rng(seed); tr=[q for q in D if q['key'] is None]; net=LNet(tr[0]['f'].shape[1]); op=torch.optim.AdamW(net.parameters(),1e-3,weight_decay=.05); run=[]
    for n in range(steps):
        for g in op.param_groups: g['lr']=1e-3*min(1,n/100)*(.03+.97*.5*(1+np.cos(np.pi*n/steps)))
        P=np.zeros((B,T,tr[0]['f'].shape[1]),'float32'); X=np.zeros((B,T),'float32'); H=np.ones((B,T),'float32'); ok=np.zeros((B,T),'float32'); v=np.zeros(B,int); gg=np.zeros((B,2),'float32')
        for b,i in enumerate(rng.integers(0,len(tr),B)):
            q=tr[i]; m=min(T,len(q['l'])); P[b,:m]=q['f'][:m]; X[b,:m]=(q['l'][:m]-st[0])/st[1]; ok[b,:m]=q['ok'][:m]; v[b]=q['v']=='am_fenrir'
            if rng.random()<.5: H[b]=rng.random(T)<rng.uniform(.2,1)
            if rng.random()<.5: gg[b]=[(q['l'].mean()-st[2])/st[3],1]
        P,X,H,ok,v,gg=map(torch.tensor,(P,X,H,ok,v,gg)); t=torch.sigmoid(torch.randn(B)); e=torch.randn_like(X); xt=(1-t[:,None])*e+t[:,None]*X; o=net(P,torch.where(H>0,xt,X),H,v,t,gg); w=H*ok; l=(w*(o-X+e)**2).sum()/w.sum(); op.zero_grad(); l.backward(); op.step(); run.append(l.item())
    print('length loss',np.mean(run[-200:]).round(3)); net.eval(); return net
@torch.no_grad()
def lengths(net,st,f,v=0,seed=0,steps=16,pace=None,n=1):
    """One sampled set of lengths (s); n > 1 averages logs of several samples. pace: standardized mean log length, or None."""
    g=torch.Generator().manual_seed(seed); p=torch.tensor(np.asarray(f,'float32'))[None].expand(n,-1,-1); z=torch.randn(n,len(f),generator=g); h=torch.ones(n,len(f)); vv=torch.full((n,),v); gg=torch.tensor([[0.,0.] if pace is None else [float(pace),1.]]).expand(n,-1); ts=torch.linspace(0,1,steps+1)
    for a,b in zip(ts[:-1],ts[1:]): k=net(p,z,h,vv,a.expand(n),gg); k=net(p,z+(b-a)/2*k,h,vv,((a+b)/2).expand(n),gg); z=z+(b-a)*k
    return np.exp(z.mean(0).numpy()*st[1]+st[0])
if __name__=='__main__':
    torch.set_num_threads(int(ARG[0]) if ARG else 1); D=pickle.load(open('/root/prac/maskdata.pkl','rb')); st=prep(D); net=train_len(D,st); torch.save((net.state_dict(),st),'/root/prac/masklen.pt'); te=[q for q in D if q['key'] and q['v']=='am_michael']; fe={q['key']:q for q in D if q['key'] and q['v']=='am_fenrir'}
    r=lambda A,B:np.corrcoef(np.concatenate([np.log(a[1:-1]) for a in A]),np.concatenate([np.log(b[1:-1]) for b in B]))[0,1]; S=[[lengths(net,st,q['f'],0,s) for q in te] for s in range(4)]; M=[lengths(net,st,q['f'],0,9,n=24) for q in te]; R=[q['d'] for q in te]; sd=lambda A:np.concatenate([np.log(a[1:-1]) for a in A]).std()
    print('one sample r %.2f spread %.2f; average of 24 r %.2f spread %.2f; other voice r %.2f; samples with each other %.2f; total length against voice %.2f'%(np.mean([r(s,R) for s in S]),sd(S[0])/sd(R),r(M,R),sd(M)/sd(R),r([fe[q['key']]['d'] for q in te],R),r(S[0],S[1]),np.mean([s.sum()/x.sum() for s,x in zip(S[0],R)])))
