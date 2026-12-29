"""Tongue body as an arc of fixed radius (2.45 cm): centre found per frame by the edge
strength summed along the arc, with a Viterbi pass that limits frame-to-frame motion. In /k/ and /g/ closures the tongue merges with
the palate in the picture; there the arc is required to touch the palate, because the sound shows that the tract is closed."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, cv2, sys
from scipy.ndimage import map_coordinates
G=np.load(f'{DATA}/G.npy',mmap_mode='r'); N=len(G); R=2.45*28
A=np.radians(np.arange(92,198,4.)); gx=np.arange(174,247,2.5); gy=np.arange(88,146,2.5); CX,CY=np.meshgrid(gx,gy); C=np.c_[CX.ravel(),CY.ravel()]
W=np.where(np.degrees(A)<110,.7,1.)
def score(g):
    g=np.asarray(g); g=g-cv2.GaussianBlur(g,(0,0),30); g=g/(g[20:190,100:300].std()); a=cv2.GaussianBlur(g,(0,0),1.6); s=[]
    for off in (-9,-5,-2,2,5,9):
        X=C[:,:1]+(R+off)*np.cos(A)[None]; Y=C[:,1:]-(R+off)*np.sin(A)[None]; s.append(map_coordinates(a,[Y,X],order=1,mode='nearest'))
    s=np.array(s); d=(s[1]+s[2])/2-(s[3]+s[4])/2; rim=s[2]-(s[0]+s[5])/2
    e=np.tanh(1.5*(d+.4*rim)); return (e*W).sum(1)/W.sum()
def beyond():
    """How far (px) each candidate arc passes the hard and soft palate, from the walls measured on the film (vt/geometry.py, KNS)."""
    from vt.geometry import KNS; o=np.array([335-4*28.,70+1.6*28]); th=np.radians(np.arange(95,176,5.)); wall=28*(-KNS.phar_x+(KNS.pal_y[0]+KNS.phar_x)*(np.pi-th)/(np.pi/2)); d=np.stack([np.cos(th),-np.sin(th)],1); c=C-o; b=c@d.T; per=(c**2).sum(1)[:,None]-b**2; return (b+np.sqrt(np.maximum(R*R-per,0))-wall).max(1)
def velar_closures():
    """Picture times of /k/ and /g/ closures heard in the sound track."""
    import json, re; E=json.load(open('results/film_events.json')); L=np.load('results/sync.npz')['lag']; out=[]
    for e,l in zip(E,L):
        n=e['item'].replace("'",''); on,off=e['v_on']*.001,e['v_off']*.001
        if n[2:3] in ('k','g') and len(n)>=4: out.append(((e['clo']*.001 if e.get('clo') else on-.10)-l,(e['burst']*.001 if e.get('burst') else on-.01)-l))
        if n[-1]=='k': out.append((off-l,off+.12-l))
    src=open('film/sentences.py').read(); lag=(-.018,-.050)
    for q,l in zip(re.findall(r'S[12] = """(.*?)"""',src,re.S),lag): out+=[(float(a)-l,float(b)-l) for p,a,b in (w.split() for w in q.split('|')) if p in ('k','g')]
    return out
def sc1(t):
    cv2.setNumThreads(1); return score(G[t])
def main():
    from multiprocessing import Pool
    global sc1
    with Pool(4) as p: S=np.array(p.map(sc1,range(N),chunksize=50))
    # the posterior surface cannot pass the pharyngeal wall
    S=S-3.*np.maximum(0,(112-(C[:,0]-R))/6)[None]; bd=beyond(); S=S-1.5*np.maximum(0,(bd-3)/6)[None]; tm=(np.arange(N)+48)/30.005; vc=np.array([any(a+.015<q<b for a,b in velar_closures()) for q in tm]); S[vc]-=1.5*np.maximum(0,(-bd-3)/6)[None];     # nor the palate by more than the compression of the tissue
    D2=((C[:,None]-C[None])**2).sum(-1); pen=np.minimum(.0012*D2,.35)
    V=S[0].copy(); B=np.zeros((N,len(C)),int)
    for t in range(1,N):
        q=V[None]-pen; B[t]=q.argmax(1); V=S[t]+q[np.arange(len(C)),B[t]]
    p=np.zeros(N,int); p[-1]=V.argmax()
    for t in range(N-1,0,-1): p[t-1]=B[t,p[t]]
    # sub-grid refinement by the local score-weighted mean
    out=np.zeros((N,3))
    for t in range(N):
        w=np.exp((S[t]-S[t,p[t]])*25)*(D2[p[t]]<=20); out[t,:2]=(w[:,None]*C).sum(0)/w.sum(); out[t,2]=S[t,p[t]]
    # width of the score peak as an uncertainty (px)
    sd=np.array([np.sqrt((np.exp((S[t]-S[t].max())*25)[:,None]*(C-out[t,:2])**2).sum(0)/np.exp((S[t]-S[t].max())*25).sum()) for t in range(N)])
    np.savez(f'{DATA}/body.npz',c=out,sd=sd,closure=vc); print('score pct',np.percentile(out[:,2],[1,10,50]).round(2),'sd px median',np.median(sd,0).round(1))
main()
