"""One network over plan, movement, and hearing. Parts are hidden and predicted from the rest: hearing from movement (forward), movement from hearing (inverse), everything after a moment (plan ahead), short spans, or everything from the plan. Two losses: flow matching (commits to one version) and squared error (average)."""
import sys,pickle,time,numpy as np,torch,torch.nn as nn; K=64; NM=14; DEV="cuda" if torch.cuda.is_available() else "cpu"
class Block(nn.Module):
    def __init__(s,d,h): super().__init__(); s.h=h; s.a=nn.LayerNorm(d); s.q=nn.Linear(d,3*d); s.o=nn.Linear(d,d); s.b=nn.LayerNorm(d); s.f=nn.Sequential(nn.Linear(d,3*d),nn.GELU(),nn.Linear(3*d,d)); s.t=nn.Linear(d,2*d); nn.init.zeros_(s.t.weight); nn.init.zeros_(s.t.bias)
    def forward(s,x,c,cs):
        B,T,D=x.shape; g,u=s.t(c)[:,None].chunk(2,-1); q,k,v=s.q(s.a(x)*(1+g)).reshape(B,T,3,s.h,-1).permute(2,0,3,1,4); r=lambda z:torch.stack([z[...,::2]*cs[0]-z[...,1::2]*cs[1],z[...,1::2]*cs[0]+z[...,::2]*cs[1]],-1).flatten(-2); x=x+s.o(nn.functional.scaled_dot_product_attention(r(q),r(k),v).transpose(1,2).reshape(B,T,D)); return x+s.f(s.b(x)*(1+u))
class Net(nn.Module):
    def __init__(s,np_,d=192,h=6,n=5):
        super().__init__(); s.d=d; s.h=h; s.p=nn.Sequential(nn.Linear(np_,d),nn.GELU(),nn.Linear(d,d)); s.m=nn.Linear(NM+1,d); s.e=nn.Linear(K+1,d); s.v=nn.Embedding(2,d); s.t=nn.Sequential(nn.Linear(33,d),nn.GELU(),nn.Linear(d,d)); s.c=nn.Conv1d(d,d,7,padding=3,groups=d); s.b=nn.ModuleList([Block(d,h) for _ in range(n)]); s.n=nn.LayerNorm(d); s.o=nn.Linear(d,NM+K); nn.init.zeros_(s.o.weight); nn.init.zeros_(s.o.bias)
    def forward(s,p,x,hid,v,t):
        """x: movement and hearing, hidden parts replaced by the noisy version; hid: frames x 2 (1 = hidden)."""
        f=2**torch.linspace(0,8,16,device=t.device)*np.pi/8; c=s.t(torch.cat([torch.sin(t[:,None]*f),torch.cos(t[:,None]*f),t[:,None]],1))+s.v(v); z=s.p(p)+s.m(torch.cat([x[...,:NM],hid[...,:1]],-1))+s.e(torch.cat([x[...,NM:],hid[...,1:]],-1)); z=z+s.c(z.transpose(1,2)).transpose(1,2); T=z.shape[1]; q=s.d//s.h//2; a=torch.arange(T,device=t.device)[:,None]*1000.**(-torch.arange(q,device=t.device)/q); cs=(torch.cos(a),torch.sin(a))
        for b in s.b: z=b(z,c,cs)
        return s.o(s.n(z))
def hide(T,rng):
    """Which frames are hidden, for movement and for hearing."""
    h=np.zeros((T,2),'float32'); u=rng.random()
    if u<.2: h[:,1]=1
    elif u<.35: h[:,0]=1
    elif u<.55: h[rng.integers(5,T-5):]=1
    elif u<.75: h[:]=1
    else:
        for j in (0,1) if rng.random()<.5 else (None,):
            for _ in range(rng.integers(1,4)): n=int(np.exp(rng.uniform(np.log(5),np.log(100)))); a=rng.integers(0,max(1,T-n)); h[a:a+n,slice(None) if j is None else j]=1
    if h.sum()==0: h[T//3:2*T//3]=1
    return h
class Data:
    def __init__(s,D):
        s.D=D; tr=[q for q in D if q['key'] is None]; H=np.concatenate([q['h'] for q in tr]).astype('float32'); s.hm=H.mean(0); C=np.cov((H[::3]-s.hm).T); w,V=np.linalg.eigh(C); s.V=V[:,::-1][:,:K].astype('float32'); s.w=w[::-1][:K]; s.kept=s.w.sum()/w.sum(); s.hs=(s.w**.35).astype('float32'); s.hs*=np.sqrt(s.w.sum()/(s.w/s.hs**2).sum()/s.w.sum()*(s.w/s.hs**2).sum()/K) if False else 1; s.hs*=np.sqrt((s.w/s.hs**2).mean()); M=np.concatenate([q['m'] for q in tr]); s.mm=M.mean(0); s.ms=M.std(0)
        for q in D: q['x']=np.concatenate([(q['m']-s.mm)/s.ms,((q['h'].astype('float32')-s.hm)@s.V)/s.hs],1).astype('float32')
    def back(s,x): return x[...,:NM]*s.ms+s.mm,(x[...,NM:]*s.hs)@s.V.T+s.hm
def train(kind,D,minutes,seed=0,T=160,B=16,log=print):
    torch.manual_seed(seed); rng=np.random.default_rng(seed); tr=[q for q in D.D if q['key'] is None]; net=Net(tr[0]["plan"].shape[1]).to(DEV); ema={k:v.clone() for k,v in net.state_dict().items()}; op=torch.optim.AdamW(net.parameters(),1e-3,weight_decay=.02,betas=(.9,.98)); t0=time.time(); n=0; run=[]; log(kind,'parameters',sum(p.numel() for p in net.parameters())); W=np.array([len(q['x']) for q in tr],float); W/=W.sum()
    while (el:=time.time()-t0)<60*minutes:
        fr=el/60/minutes; lr=1.2e-3*min(1,n/200)*(.05+.95*.5*(1+np.cos(np.pi*fr)))
        for g in op.param_groups: g['lr']=lr
        P=np.zeros((B,T,tr[0]['plan'].shape[1]),'float32'); X=np.zeros((B,T,NM+K),'float32'); H=np.zeros((B,T,2),'float32'); ok=np.zeros((B,T),'float32'); v=np.zeros(B,int)
        for b,i in enumerate(rng.choice(len(tr),B,p=W)): q=tr[i]; L=len(q['x']); a=rng.integers(0,max(1,L-T+1)); m=min(T,L-a); P[b,:m]=q['plan'][a:a+m]; X[b,:m]=q['x'][a:a+m]; H[b]=hide(T,rng); ok[b,:m]=1; v[b]=q['v']=='am_fenrir'
        if rng.random()<.1: P[:B//2]=0
        P,X,H,ok,v=map(lambda a:torch.tensor(a).to(DEV),(P,X,H,ok,v)); Hx=torch.cat([H[...,:1].expand(-1,-1,NM),H[...,1:].expand(-1,-1,K)],-1)
        if kind=='flow': t=torch.sigmoid(torch.randn(B,device=DEV)); e=torch.randn_like(X); xt=(1-t[:,None,None])*e+t[:,None,None]*X; y=X-e
        else: t=torch.ones(B,device=DEV); xt=torch.zeros_like(X); y=X
        o=net(P,torch.where(Hx>0,xt,X),H,v,t); wt=Hx*ok[...,None]; wt=wt*torch.cat([torch.full((NM,),K/NM),torch.ones(K)]).to(DEV); l=(wt*(o-y)**2).sum()/wt.sum(); op.zero_grad(); l.backward(); nn.utils.clip_grad_norm_(net.parameters(),1.); op.step(); n+=1; run.append(l.item())
        dc=min(.998,n/(n+50)); 
        with torch.no_grad():
            for k,z in net.state_dict().items(): ema[k].mul_(dc).add_(z,alpha=1-dc)
        if n%100==0: log(kind,n,round(el),'s loss',round(np.mean(run[-100:]),3),flush=True); torch.save(ema,f'/root/prac/mask_{kind}.pt')
    torch.save(ema,f'/root/prac/mask_{kind}.pt'); log('done',n); net.load_state_dict(ema); return net
@torch.no_grad()
def fill(net,kind,plan,x,hid,v=0,seed=0,steps=20,temp=1.):
    """The hidden parts of one sentence (plan: frames x features, x: standardized streams, hid: frames x 2)."""
    net.eval(); p,x,h=(torch.tensor(np.asarray(a,'float32'))[None] for a in (plan,x,hid)); hx=torch.cat([h[...,:1].expand(-1,-1,NM),h[...,1:].expand(-1,-1,K)],-1); v=torch.tensor([v])
    if kind!='flow': o=net(p,torch.where(hx>0,torch.zeros_like(x),x),h,v,torch.ones(1)); return torch.where(hx>0,o,x)[0].numpy()
    g=torch.Generator().manual_seed(seed); z=temp*torch.randn(x.shape,generator=g); ts=torch.linspace(0,1,steps+1)
    for a,b in zip(ts[:-1],ts[1:]):
        k=net(p,torch.where(hx>0,z,x),h,v,a[None]); zm=z+(b-a)/2*k; k=net(p,torch.where(hx>0,zm,x),h,v,((a+b)/2)[None]); z=z+(b-a)*k
    return torch.where(hx>0,z,x)[0].numpy()
if __name__=='__main__':
    kind,mins,thr=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]); torch.set_num_threads(thr); D=Data(pickle.load(open('/root/prac/maskdata0.pkl','rb'))); print('hearing kept',round(float(D.kept),3),'sentences',len(D.D)); train(kind,D,mins)
