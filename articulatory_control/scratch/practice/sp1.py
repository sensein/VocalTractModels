import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
from film.tongue_fit_sound import *; import film.say as SAY
out={}; J=[]
def pts(z): return np.array(jax.vmap(surface)(jnp.array(z,'f4')))
for nm in ('picown','v3'):
    for i in (0,1):
        K=pickle.load(open(f'{DATA}/fitsound_{nm}_{i}.pkl','rb')); T=len(K['z']); tc=K['case']['t0']+np.arange(T)*DT; lips,lh=map(np.array,extras(tc,LAGS[i])); out[('film',(nm,i))]=dict(P=pts(K['z']),j=np.array(K['j']),lips=lips,t0=tc[0]); 
        if nm=='picown': J.append((('film',i),ref(tc[0],int(T*DT*16000)),16000))
from swap import load
for k,r in load().items(): K=r['K']; out[('prac',k)]=dict(P=pts(K['z']),j=np.array(K['j']),lips=np.array(K['lips']))
pickle.dump(out,open('/root/prac/points.pkl','wb')); pickle.dump(J,open('/root/cw/filmwin.in','wb')); print({k:[np.shape(v) for v in o.values()] for k,o in list(out.items())[:2]},NT); print(out[('film',('picown',0))]['lips'][::80].round(2).tolist(), out[('prac','d1')]['lips'][::60].round(2).tolist())
