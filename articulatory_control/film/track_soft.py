"""Lip edges, tongue dorsum, tongue root, and hyoid from the film, in the head frame.

Contours come from dynamic programming on the directional intensity gradient,
with smoothness along the contour and between frames. Uncertainty per point is
the spread of solutions under three blur scales and two smoothness settings.
"""
import numpy as np, cv2, sys, pathlib; sys.path.insert(0,str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
from scipy.ndimage import map_coordinates, gaussian_filter1d, median_filter
from film.track_rigid import BEAD
S0=48; I=np.load(sys.argv[1],mmap_mode='r'); Z=np.load(sys.argv[2]); N=1720-S0       # frame index t here = film frame - S0
Ui=median_filter(Z['Uinc'][S0:S0+N],(3,1)); th=np.radians(median_filter(Z['hrot'][S0:S0+N],5))
REF=np.array([335.,70.])           # upper incisor edge in the reference frame
def warp(t):
    im=(np.clip(np.asarray(I[t+S0]),0,1)*255).astype('u1'); im=cv2.inpaint(im,BEAD,3,cv2.INPAINT_TELEA).astype('f4')/255
    c,q=np.cos(th[t]),np.sin(th[t]); M=np.float32([[c,-q,Ui[t,0]-c*REF[0]+q*REF[1]],[q,c,Ui[t,1]-q*REF[0]-c*REF[1]]])
    return cv2.warpAffine(im,M,(480,360),flags=cv2.INTER_LINEAR|cv2.WARP_INVERSE_MAP,borderMode=cv2.BORDER_REPLICATE)
def tohead(P):
    d=P[S0:S0+N]-Ui; c,q=np.cos(th),np.sin(th); return np.c_[c*d[:,0]+q*d[:,1],-q*d[:,0]+c*d[:,1]]+REF
import os
if os.path.exists(f'{DATA}/G.npy'): G=np.load(f'{DATA}/G.npy')
else: G=np.stack([warp(t) for t in range(N)]); np.save(f'{DATA}/G.npy',G)
CAP=1.0
def dp(cost,smooth,prev=None,wt=0.):
    n,m=cost.shape; r=np.arange(m); c=cost.copy()
    if prev is not None: c=c+np.minimum(wt*(r[None]-prev[:,None])**2,CAP)
    D=np.zeros_like(c); B=np.zeros((n,m),int); D[0]=c[0]; pen=smooth*(r[:,None]-r[None])**2
    for i in range(1,n):
        q=D[i-1][None]+pen; B[i]=q.argmin(1); D[i]=c[i]+q[r,B[i]]
    p=np.zeros(n,int); p[-1]=D[-1].argmin()
    for i in range(n-1,0,-1): p[i-1]=B[i,p[i]]
    return p.astype(float)
def track(cost_t,smooth,wt):
    """Forward then backward temporal pass."""
    T=len(cost_t); P=[dp(cost_t[0],smooth)]
    for t in range(1,T): P.append(dp(cost_t[t],smooth,P[-1],wt))
    Q=[None]*T; Q[-1]=P[-1]
    for t in range(T-2,-1,-1): Q[t]=dp(cost_t[t],smooth,0.5*(P[t]+Q[t+1]),wt*1.5)
    return np.array(Q)
# --- tongue dorsum: rays from a centre inside the tongue; bright inside, dark outside
cx,cy=208.,115.; ang=np.radians(np.arange(84,204,3.)); rad=np.arange(40,104,1.)
xs=cx+rad[None]*np.cos(ang)[:,None]; ys=cy-rad[None]*np.sin(ang)[:,None]
BWT=np.clip((np.degrees(ang)-118)/15,-.4,1)      # the velum lies behind the dorsum; above it only the palate does
def polar(blur):
    out=[]
    for g in G:
        s=map_coordinates(cv2.GaussianBlur(g,(0,0),blur),[ys,xs],order=1,mode='nearest'); k=5
        d=np.zeros_like(s); c=np.cumsum(np.pad(s,((0,0),(1,0))),1)
        for r in range(k,s.shape[1]-k): d[:,r]=(c[:,r]-c[:,r-k])/k-(c[:,r+k]-c[:,r])/k
        q=np.zeros_like(s); q[:,k:-k]=s[:,k:-k]-.5*(s[:,:-2*k]+s[:,2*k:])      # bright rim on the tongue surface
        d=d/(d.std()+1e-6)+0.5*q/(q.std()+1e-6); out.append(-d+BWT[:,None]*BIAS*np.arange(s.shape[1])[None])   # prefer the inner of two edges (velum lies outside)
    return np.array(out)
BIAS=float(os.environ.get('BIAS','.012')); FAST='FAST' in os.environ
CACHE=f'{DATA}/dors.npz'
if os.path.exists(CACHE): _c=np.load(CACHE); runs=list(_c['runs'])
else: runs=[track(polar(b),s,w) for b,s,w in (((1.8,.15,.04),) if FAST else ((1.4,.15,.01),(1.8,.15,.01),(1.8,.3,.02),(2.6,.15,.01)))]
np.savez(CACHE,runs=runs); R=np.array(runs)+rad[0]; dors=np.median(R,0); dsd=R.std(0)
if FAST: np.save(sys.argv[3],dors); sys.exit()
# --- tongue root and posterior wall: rows y=120..215; pharyngeal airway is dark
yy=np.arange(118,216,4); xr=np.arange(108,190)
def rows(blur,sign):
    out=[]
    for g in G:
        s=cv2.GaussianBlur(g,(0,0),blur)[yy][:,xr]; k=5; d=np.zeros_like(s); c=np.cumsum(np.pad(s,((0,0),(1,0))),1)
        for r in range(k,s.shape[1]-k): d[:,r]=((c[:,r+k]-c[:,r])-(c[:,r]-c[:,r-k]))/k
        d/=(d.std()+1e-6); out.append(-sign*d)
    return np.array(out)
wall=track(rows(1.8,-1)[:,:,:26],.3,.1)+xr[0]
c=rows(1.8,1)
for t in range(N):
    for i in range(len(yy)): c[t,i,:int(wall[t,i]-xr[0]+5)]=5
R2=np.array([track(c,s,w) for s,w in ((.15,.04),(.3,.08))])+xr[0]; root=R2.mean(0); rsd=R2.std(0)
# --- lips: the dark gap between them, searched over columns 338..368; the narrowest opening is kept
Li=tohead(Z['Linc'])
cols=np.arange(338,368,3); ry=np.arange(30,150)
def lipc(sign,k=5):
    out=[]
    for g in G:
        q=cv2.GaussianBlur(g,(0,0),1.4)[ry][:,cols].T; c=np.cumsum(np.pad(q,((0,0),(1,0))),1); d=np.zeros_like(q)
        for r in range(k,q.shape[1]-k): d[:,r]=sign*((c[:,r+k]-c[:,r])-(c[:,r]-c[:,r-k]))/k
        out.append(-d/.012)
    return np.array(out)
cl=lipc(+1); rr=ry[None]                                          # lower lip: dark above, bright below, near the lower incisor
for t in range(N):
    off=ry-Li[t,1]; cl[t]+=9*((off<-36)|(off>22))
loc=track(cl,.12,.002)
cu=lipc(-1)                                                        # upper lip: bright above, dark below; it moves little
for t in range(N):
    cu[t]+=9*((ry<48)|(ry>84))
    for i in range(len(cols)): cu[t,i]+=np.where(np.arange(len(ry))>loc[t,i]+2,9,0)
upc=track(cu,.12,.02); up=upc+30; lo=loc+30; gap=np.maximum(np.median(lo-up,1),0)
# darkness of the gap: a closed pair of lips has no dark band between the edges
# --- hyoid: template
tm=cv2.GaussianBlur(G[100-S0],(0,0),1.5)[202:240,166:206]; hy=np.zeros((N,3))
for t in range(N):
    w=cv2.GaussianBlur(G[t],(0,0),1.5)[165:262,140:240]; r=cv2.matchTemplate(w,tm,cv2.TM_CCOEFF_NORMED); _,mx,_,l=cv2.minMaxLoc(r); hy[t]=[140+l[0]+24,165+l[1]+20,mx]
np.savez(sys.argv[3],dors=dors,dsd=dsd,ang=ang,cxy=[cx,cy],root=root,rsd=rsd,wall=wall,yy=yy,up=up,lo=lo,gap=gap,cols=cols,hy=hy,Linc=tohead(Z['Linc']),menton=tohead(Z['menton']),S0=S0)
print('dorsum sd px median',np.median(dsd),'root sd',np.median(rsd),'hyoid cc',np.median(hy[:,2]))
