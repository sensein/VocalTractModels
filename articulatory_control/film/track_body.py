"""Tongue body as an arc of fixed radius (2.45 cm): centre found per frame by the edge
strength summed along the arc, with a Viterbi pass that limits frame-to-frame motion."""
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
def sc1(t):
    cv2.setNumThreads(1); return score(G[t])
def main():
    from multiprocessing import Pool
    global sc1
    with Pool(4) as p: S=np.array(p.map(sc1,range(N),chunksize=50))
    # the posterior surface cannot pass the pharyngeal wall
    S=S-3.*np.maximum(0,(112-(C[:,0]-R))/6)[None]; D2=((C[:,None]-C[None])**2).sum(-1); pen=np.minimum(.0012*D2,.35)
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
    np.savez(f'{DATA}/body.npz',c=out,sd=sd); print('score pct',np.percentile(out[:,2],[1,10,50]).round(2),'sd px median',np.median(sd,0).round(1))
main()
