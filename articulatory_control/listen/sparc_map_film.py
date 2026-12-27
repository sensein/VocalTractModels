"""The map across speakers (film), the precision it needs, and the map in reverse."""
import sys; sys.argv=[sys.argv[0],'x']; exec(open('/root/prac/spmap.py').read().split("if __name__")[0]); PT=pickle.load(open('/root/prac/points.pkl','rb')); FW={k[1]:c for k,c,_ in pickle.load(open('/root/sp/filmwin.sp','rb'))}
fx=[];fy=[];fw=[]
for i in (0,1): q=PT[('film',('picown',i))]; e=FW[i]['ema']; l=FW[i]['loudness'].ravel(); n=min(len(e),len(l)); fx.append(rs(np.c_[q['P'][:,2:21].reshape(len(q['P']),-1),q['j'],q['lips']],n)); fy.append(e[:n]); fw.append(l[:n]>.15*np.percentile(l,95))
XM=feats(['points']); print('ours',XM[0].shape,'film',fx[0].shape)
def lin(tr,l,wt=None): A=np.concatenate([a for a,b in tr]); B=np.concatenate([b for a,b in tr]); w=np.ones(len(A)) if wt is None else wt; m,s=A.mean(0),A.std(0)+1e-3; Z=np.c_[(A-m)/s,np.ones(len(A))]; R=np.eye(Z.shape[1])*l; R[-1,-1]=0; M=np.linalg.solve((Z*w[:,None]).T@Z+R,(Z*w[:,None]).T@B); return lambda x:np.c_[(x-m)/s,np.ones(len(x))]@M
c2=lambda P:np.array([np.mean([np.corrcoef(P[i][fw[i]][:,j],fy[i][fw[i]][:,j])[0,1] for i in (0,1)]) for j in range(12)])
mod=[(x[w],y[w]) for x,y,w in zip(XM,Y,W)]; fil=[(x[w],y[w]) for x,y,w in zip(fx,fy,fw)]; nm=sum(len(a) for a,_ in mod); OUT={}
def show(k,P): c=c2(P); OUT[k]=P; print('film,',k.ljust(38),'%.2f'%c.mean(),c.round(2).tolist(),flush=True)
show('learned on our model only',[lin(mod,30.)(fx[i]) for i in (0,1)])
show('learned on the other film sentence',[lin([fil[1-i]],30.)(fx[i]) for i in (0,1)])
show('both, film counted 3 times',[lin(mod+[fil[1-i]],30.,np.r_[np.ones(nm),3*np.ones(len(fil[1-i][0]))])(fx[i]) for i in (0,1)])
# our own movements: precision
F0=ridge(XM); rng=np.random.default_rng(0); pts=len(XM[0][0])-6
from scipy.ndimage import gaussian_filter1d as gf
def err(mm):          # a slow, smooth error of each point (neighbors move together), rms mm in each direction
    o=[]
    for x in XM: n=len(x); e=rng.normal(size=(n+40,pts//2,2)); e=gf(gf(e,3,axis=0),2,axis=1)[20:-20]; e*=mm*.1/e.std(); y=x.copy(); y[:,:pts]+=e.reshape(n,-1); o.append(y)
    return o
def test(Xn):          # maps learned on exact points, used on points with errors
    P=[None]*len(XM)
    for f in range(4):
        g=lin([mod[i] for i in range(len(XM)) if F[i]!=f],3.)
        for i in range(len(XM)):
            if F[i]==f: P[i]=g(Xn[i])
    return P
prec={}
for mm in (0,.5,1,2): P=test(err(mm) if mm else XM); prec[f'points off by {mm} mm']=P; print('off by',mm,'mm: %.2f'%cc(P).mean())
# reverse: SPARC's reading to our points
def ctx(e,C=3): p=np.pad(e,((C,C),(0,0)),mode='edge'); return np.concatenate([p[i:len(p)-2*C+i] for i in range(2*C+1)],1)
R=[None]*len(Y)
for f in range(4):
    g=lin([(ctx(Y[i])[W[i]],XM[i][W[i]]) for i in range(len(Y)) if F[i]!=f],30.)
    for i in range(len(Y)):
        if F[i]==f: R[i]=g(ctx(Y[i]))
d=np.concatenate([(r-x)[w][:,:pts] for r,x,w in zip(R,XM,W)]).reshape(-1,pts//2,2); a=np.concatenate([x[w][:,:pts] for x,w in zip(XM,W)]).reshape(-1,pts//2,2); print('reverse, our tongue points from SPARC: off by mm rms',(10*np.sqrt((d**2).sum(-1).mean())).round(2),'by node',(10*np.sqrt((d**2).sum(-1).mean(0))).round(1).tolist(),'spread of the points themselves',(10*np.sqrt(((a-a.mean(0))**2).sum(-1).mean())).round(2))
g=lin([(ctx(Y[i])[W[i]],XM[i][W[i]]) for i in range(len(Y))],30.)
for i in (0,1): r=g(ctx(fy[i])); d=(r-fx[i])[fw[i]][:,:pts].reshape(-1,pts//2,2); a=fx[i][fw[i]][:,:pts].reshape(-1,pts//2,2); d0=d-d.mean(0); print('film sentence',i+1,'from SPARC reading of its sound: off by',(10*np.sqrt((d**2).sum(-1).mean())).round(2),'after removing the mean offset',(10*np.sqrt((d0**2).sum(-1).mean())).round(2),'spread',(10*np.sqrt(((a-a.mean(0))**2).sum(-1).mean())).round(2))
pickle.dump((N,S,prec),open('/root/prac/spmap_prec.pkl','wb')); pickle.dump(OUT,open('/root/prac/spmap_film.pkl','wb'))
