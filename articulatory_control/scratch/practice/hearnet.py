"""What the model will be heard to do: a small network from its whole state (points, jaw, lips, airway, velum, glottis, breath, larynx height) to SPARC's channels, learned from its own speech. Saved as arrays for the controller."""
import sys,glob,os; sys.path.insert(0,'/root/ac'); sys.argv=['x']; from control.speak import *; import torch; torch.set_num_threads(3)
def rs(v,n): t=(np.arange(n)+.5)*.02; v=np.asarray(v,float).reshape(len(v),-1); a=np.arange(len(v))*.005; return np.stack([np.interp(t,a,x) for x in v.T],1)
surf=jax.jit(jax.vmap(lambda z: surface(z)[2:NT].reshape(-1)))
def state(q): return np.c_[np.asarray(q['P'])[:,2:].reshape(len(q['P']),-1),q['j'],q['lips'],np.log(np.maximum(q['A'],.01)),q['L'].sum(1),q['lh'],q['ve'],np.log(np.maximum(q['ga'],.005)),q['ps']/8]
def fromK(r):
    K=r['K']; seg=r['seg']; T=len(K['z']); return np.c_[np.array(surf(jnp.array(K['z']))),K['j'],K['lips'],np.log(np.maximum(K['A'],.01)),K['L'].sum(1),K['lh'],velum(seg,T),np.log(np.maximum(folds(seg,T),.005)),breath(seg,r['acc'],T)/8]
def pairs(extra=()):
    X=pickle.load(open('/root/prac/spx.pkl','rb')); E={k:c for k,c in pickle.load(open('/root/sp/map.out','rb'))}; D=[(s,rs(state(q),len(E[n]['ema'])),E[n]['ema'],E[n]['loudness']) for n,s,q in X]
    for f in extra:
        for k,(r,c) in pickle.load(open(f,'rb')).items(): D.append((k,rs(fromK(r),len(c['ema'])),c['ema'],c['loudness']))
    return D
class Net(torch.nn.Module):
    def __init__(s,d): super().__init__(); s.i=torch.nn.Conv1d(d,64,1); s.a=torch.nn.Conv1d(64,64,5,padding=2); s.b=torch.nn.Conv1d(64,64,5,padding=2); s.o=torch.nn.Conv1d(64,12,1); s.l=torch.nn.Conv1d(d,12,1); s.d=torch.nn.Dropout(.2)
    def forward(s,x): h=s.d(torch.tanh(s.a(s.i(x)))); return s.o(s.d(torch.tanh(s.b(h))))+s.l(x)
def fit(D,leave=(),seeds=2,ep=120):
    tr=[q for q in D if q[0] not in leave]; A=np.concatenate([q[1] for q in tr]); B=np.concatenate([q[2] for q in tr]); m,s,my,sy=A.mean(0),A.std(0)+.05,B.mean(0),B.std(0); Z=[torch.tensor(((q[1]-m)/s).T[None].astype('float32')) for q in tr]; Y=[torch.tensor(((q[2]-my)/sy).T[None].astype('float32')) for q in tr]; w=[torch.tensor((.1+.9*(q[3]>.1*np.percentile(q[3],95))).astype('float32'))[None,None] for q in tr]; N=[]
    for sd in range(seeds):
        torch.manual_seed(sd); n=Net(A.shape[1]); st=ep*((len(tr)+3)//4); op=torch.optim.AdamW(n.parameters(),2e-3,weight_decay=.1); sch=torch.optim.lr_scheduler.OneCycleLR(op,4e-3,total_steps=st+1); g=np.random.default_rng(sd)
        for e in range(ep):
            pm=g.permutation(len(tr))
            for b in range(0,len(pm),4): l=sum(((n(Z[i]+.1*torch.randn_like(Z[i]))-Y[i])**2*w[i]).sum() for i in pm[b:b+4])/sum(12*w[i].sum() for i in pm[b:b+4]); op.zero_grad(); l.backward(); op.step(); sch.step()
        n.eval(); N.append({k:v.numpy() for k,v in n.state_dict().items()})
    return dict(m=m.astype('f4'),s=s.astype('f4'),my=my.astype('f4'),sy=sy.astype('f4'),N=N)
def run(H,X):
    """The same network in jax: frames by features in, frames by channels out."""
    x=((X-H['m'])/H['s']).astype('float32'); o=0.
    c=lambda x,w,b:jax.lax.conv_general_dilated(x.T[None].astype('float32'),w,(1,),'SAME' if w.shape[2]>1 else 'VALID')[0].T+b
    for n in H['N']: h=jnp.tanh(c(c(x,n['i.weight'],n['i.bias']),n['a.weight'],n['a.bias'])); h=jnp.tanh(c(h,n['b.weight'],n['b.bias'])); o=o+(c(h,n['o.weight'],n['o.bias'])+c(x,n['l.weight'],n['l.bias']))/len(H['N'])
    return o*H['sy']+H['my']
if __name__=='__main__':
    D=pairs(); te={'d2','d7','E','H'}; H=fit(D,te); r=[]
    for q in D:
        if q[0] in te: p=np.array(run(H,f4(q[1]))); w=q[3]>.1*np.percentile(q[3],95); r.append(np.mean([np.corrcoef(p[w,j],q[2][w,j])[0,1] for j in range(12)]))
    print('left-out sentences r %.2f'%np.mean(r),len(D)); H=fit(D); pickle.dump(H,open('/root/prac/hearnet.pkl','wb'))
