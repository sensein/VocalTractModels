"""Test of the masked network on the practice sentences (left out): movement made from the plan, hearing from movement, movement from hearing; agreement, size, speed, and how much samples differ. Writes movements for SPARC."""
import sys; ARG=sys.argv[1:]; sys.argv=['x']; sys.path.insert(0,'/root/prac'); from masknet import *; torch.set_num_threads(int(ARG[0]) if ARG else 2)
D=Data(pickle.load(open('/root/prac/maskdata.pkl','rb'))); te=[q for q in D.D if q['key']]; T={(q['v'],q['key']):q for q in te}; te=[q for q in te if q['v']=='am_michael']; OUT={}
def sp(m): return np.sqrt((np.diff(m[:,:12],axis=0)**2).sum(1)).mean()*100
def r(a,b): return np.mean([np.corrcoef(a[:,j],b[:,j])[0,1] for j in range(a.shape[1])])
def row(n,A,B): print(n.ljust(44),'r %.2f size %.2f speed %.2f pitch r %.2f size %.2f loud r %.2f'%(np.mean([r(a[:,:12],b[:,:12]) for a,b in zip(A,B)]),np.mean([a[:,:12].std(0).mean()/b[:,:12].std(0).mean() for a,b in zip(A,B)]),np.mean([sp(a)/sp(b) for a,b in zip(A,B)]),np.mean([np.corrcoef(a[:,12],b[:,12])[0,1] for a,b in zip(A,B)]),np.mean([a[:,12].std()/b[:,12].std() for a,b in zip(A,B)]),np.mean([np.corrcoef(a[:,13],b[:,13])[0,1] for a,b in zip(A,B)])))
def hr(n,A,B):          # hearing, ms x 48 bands: agreement at 10 ms and the size of the fast part (within 10 ms)
    f=lambda h:h.reshape(-1,10,48); print(n.ljust(44),'hearing r %.2f size %.2f; fast part r %.2f size %.2f'%(np.mean([r(f(a).mean(1),f(b).mean(1)) for a,b in zip(A,B)]),np.mean([f(a).mean(1).std(0).mean()/f(b).mean(1).std(0).mean() for a,b in zip(A,B)]),np.mean([np.corrcoef((f(a)-f(a).mean(1,keepdims=True))[:,:,:16].ravel(),(f(b)-f(b).mean(1,keepdims=True))[:,:,:16].ravel())[0,1] for a,b in zip(A,B)]),np.mean([(f(a)-f(a).mean(1,keepdims=True)).std()/(f(b)-f(b).mean(1,keepdims=True)).std() for a,b in zip(A,B)])))
M=[D.back(q['x'])[0] for q in te]; H=[D.back(q['x'])[1] for q in te]; row('real, first and last 5% as they are',M,M); print('hearing kept by 64 numbers',round(float(D.kept),3)); hr('64 numbers against full hearing',H,[q['h'].astype('float32') for q in te])
import os
for kind in ('square','flow'):
    if not os.path.exists(f'/root/prac/mask_{kind}.pt'): continue
    net=Net(te[0]['plan'].shape[1]); net.load_state_dict(torch.load(f'/root/prac/mask_{kind}.pt')); S=(0,1) if kind=='flow' else (0,)
    P=[[D.back(fill(net,kind,q['plan'],q['x'],np.ones((len(q['x']),2)),0,s)) for q in te] for s in S]; row(kind+': all from the plan',[p[0] for p in P[0]],M); hr(kind+': all from the plan',[p[1] for p in P[0]],H)
    if len(S)>1: row('   two samples against each other',[p[0] for p in P[0]],[p[0] for p in P[1]])
    h=lambda q,a,b:np.repeat([[a,b]],len(q['x']),0); A=[D.back(fill(net,kind,q['plan']*0,q['x'],h(q,0,1))) for q in te]; hr(kind+': hearing from movement, no plan',[p[1] for p in A],H); A=[D.back(fill(net,kind,q['plan']*0,q['x'],h(q,1,0))) for q in te]; row(kind+': movement from hearing, no plan',[p[0] for p in A],M)
    for s in S:
        for q,p in zip(te,P[s]): OUT[(kind,s,q['key'])]=dict(m=p[0],h=p[1],ed=q['ed'])
pickle.dump(OUT,open('/root/prac/maskout.pkl','wb'))
