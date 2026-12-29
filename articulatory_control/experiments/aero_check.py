"""Closure voicing against Westbury & Keating (1986): constant glottal area 0.045 cm^2,
8 cm H2O, stop closures with labial, alveolar, velar place; compliant and near-rigid walls."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from vt.plant import *; from vt.inverse import *
import vt.plant as P
def dur(place, ph, ps=8.0, ag=0.045, extra=0.):
    con=[np.nan]*4; con[{"p":0,"t":1,"k":2}[place]]=-0.25
    x=np.array(full(solve(con=con,reg=.3,ref=solve(VOWELS['E'])))); 
    A,L,Ac,m,vol,surf=orifice_areas(jnp.array(x))
    Vw=jnp.array(0.);p=jnp.array(0.);voi=jnp.array(1.);tv=[];pp=[]
    dt=.001
    for i in range(250):
        Vw,p,voi,ug,uc,un=st(Vw,p,voi,ag,ps,Ac,surf,ph,extra*dt)
        tv.append(float(voi));pp.append(float(p)/980)
    return int(np.sum(np.cumprod(tv))),float(Ac),float(surf*ph.sfac),float(vol),np.round(pp[9::20][:6],1)
@jax.jit
def st(Vw,p,voi,ag,ps,Ac,surf,ph,dV): return aero_step(Vw,p,voi,ag,ps,Ac,0.,surf,dV,ph,.001)
if __name__=="__main__":
    for n,ph in dict(compliant=PH,rigid=PH._replace(kw=1e8,bw=1e6)).items():
        for pl in "ptk": print(n,pl,dur(pl,ph))
