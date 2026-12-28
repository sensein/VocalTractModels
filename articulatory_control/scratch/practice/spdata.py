"""Points and other state of the model with its sound, for the map to SPARC's channels."""
import sys; sys.path.insert(0,'/root/ac'); sys.argv=['x','none']
from control.speak import *; import glob; from scipy import signal as sg; g=speaker(); D=[]
surf=jax.jit(jax.vmap(lambda z: surface(z)[:NT]))
def add(name,sent,z,j,lips,lh,ve,ga,ps,f0,A,L,y): n=min(map(len,(z,j,lips,lh,ve,ga,ps,f0,A))); D.append((name,sent,dict(P=np.array(surf(jnp.array(z[:n]))),j=j[:n],lips=lips[:n],lh=np.asarray(lh)[:n],ve=ve[:n],ga=ga[:n],ps=ps[:n],f0=np.asarray(f0)[:n],A=A[:n],L=L[:n]),np.asarray(y,'float32')))
for f in ('r100','r080','ct2'):
    for k,r in pickle.load(open(f'/root/prac/{f}.pkl','rb')).items():
        K=r['K']; seg=r['seg']; T=len(K['z']); f0=pitch(seg,r['acc'],T); own='gl' in K; add((f,k),k,K['z'],K['j'],K['lips'],K['lh'],K['ve'] if own else velum(seg,T),K['gl'] if own else folds(seg,T),breath(seg,r['acc'],T),f0,K['A'],K['L'],r['y'])
for f in sorted(glob.glob('/root/prac/gen/*.pkl')): G=pickle.load(open(f,'rb')); add(('gen',f.split('/')[-1][:-4]),'g'+f.split('/')[-1][:-4],G['z'],G['j'],G['lips'],G['lh'],G['vel'],G['ga'],G['ps'],G['f0'],G['A'],G['Lx'],G['y'])
pickle.dump([(n,s,x) for n,s,x,_ in D],open('/root/prac/spx.pkl','wb')); pickle.dump([(n,(y/abs(y).max()*.5),16000) for n,s,x,y in D],open('/root/sp/map.in','wb')); print(len(D),sum(len(x['z' if 'z' in x else 'j']) for _,_,x,_ in D)*.005,'s')
