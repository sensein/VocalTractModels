"""Rigid tracking in the full film (pixels, 30 frames/s).

Head: sub-pixel template match of the upper dentition and maxilla (translation).
Jaw: ECC registration (rotation + translation) of the mandible, initialized from
a template match, run in parallel blocks from one reference frame.
"""
import numpy as np, cv2, sys
from multiprocessing import Pool
I=np.load(sys.argv[1],mmap_mode='r'); N=1736; R=100
BEAD=np.zeros((360,480),'u1')      # static calibration beads, pitch (17.25, 13.4) px
for k in range(-1,9): cv2.circle(BEAD,(int(round(403.1-17.25*k)),int(round(121-13.45*k))),4,255,-1)
def clean(t): return cv2.inpaint((np.clip(np.asarray(I[t]),0,1)*255).astype('u1'),BEAD,3,cv2.INPAINT_TELEA).astype('f4')/255
def B(t,s=1.2): return cv2.GaussianBlur(clean(t),(0,0),s)
def tm(ref,im,box,pad=(12,12)):
    x0,y0,x1,y1=box; px,py=pad; T=ref[y0:y1,x0:x1]; a,b=max(y0-py,0),max(x0-px,0); W=im[a:y1+py,b:x1+px]
    r=cv2.matchTemplate(W,T,cv2.TM_CCOEFF_NORMED); _,m,_,(i,j)=cv2.minMaxLoc(r)
    f=lambda l,c,u: 0 if (l-2*c+u)==0 else .5*(l-u)/(l-2*c+u)
    dx=f(r[j,i-1],r[j,i],r[j,i+1]) if 0<i<r.shape[1]-1 else 0; dy=f(r[j-1,i],r[j,i],r[j+1,i]) if 0<j<r.shape[0]-1 else 0
    return b+i+dx-x0,a+j+dy-y0,m
class Reg:
    """Masked rigid registration maximizing correlation (inverse compositional Gauss-Newton)."""
    def __init__(s,ref,poly):
        m=np.zeros(ref.shape,'u1'); cv2.fillPoly(m,[np.array(poly,'i4')],255); s.y,s.x=np.nonzero(m); s.c=np.array([s.x.mean(),s.y.mean()])
        gy,gx=np.gradient(ref); T=ref[s.y,s.x]; s.T=(T-T.mean())/T.std(); dx,dy=s.x-s.c[0],s.y-s.c[1]
        J=np.stack([gx[s.y,s.x],gy[s.y,s.x],-dy*gx[s.y,s.x]+dx*gy[s.y,s.x]],1)/T.std(); J-=J.mean(0); s.Hi=np.linalg.inv(J.T@J+1e-9*np.eye(3)); s.J=J; s.dx,s.dy=dx,dy
    def sample(s,im,p):
        c,q=np.cos(p[2]),np.sin(p[2]); X=(c*s.dx-q*s.dy+s.c[0]+p[0]).astype('f4'); Y=(q*s.dx+c*s.dy+s.c[1]+p[1]).astype('f4')
        v=cv2.remap(im,X[None],Y[None],cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)[0]; return (v-v.mean())/(v.std()+1e-9)
    def __call__(s,im,p,it=25):
        p=np.array(p,float)
        for _ in range(it):
            d=s.Hi@(s.J.T@(s.sample(im,p)-s.T)); c,q=np.cos(p[2]),np.sin(p[2]); p-=np.array([c*d[0]-q*d[1],q*d[0]+c*d[1],d[2]])
            if np.abs(d[:2]).max()<.01: break
        return p,float((s.sample(im,p)*s.T).mean())
    def pt(s,p,xy):
        c,q=np.cos(p[2]),np.sin(p[2]); d=np.array(xy,float)-s.c; return np.array([c*d[0]-q*d[1],q*d[0]+c*d[1]])+s.c+p[:2]
JP=[(228,86),(326,84),(318,110),(308,206),(268,208),(192,165)]; HP=[(240,8),(326,8),(340,70),(300,70),(240,62)]; SP=[(14,90),(106,90),(106,240),(14,240)]
def block(ts):
    cv2.setNumThreads(1); fine=B(R); co=B(R,4.); out=[]
    rg={k:(Reg(co,P),Reg(fine,P)) for k,P in dict(j=JP,h=HP,s=SP).items()}; prev={k:np.zeros(3) for k in rg}; inits=[(0,0,0),(-3,10,.03),(-6,25,.09),(4,-6,-.03),(0,4,0)]
    for n,t in enumerate(ts):
        f,c=B(t),B(t,4.); res={}
        for k,(rc,rf) in rg.items():
            best=(-1,None)
            for p0 in [prev[k]]+(inits if k=='j' else [(0,0,0),(-3,4,0),(3,-4,0)]):
                p,_=rc(c,p0); p,cc=rf(f,p)
                if cc>best[0]: best=(cc,p)
                if cc>.93: break
            res[k]=best; prev[k]=best[1]
        o=[]
        for k,pts in dict(h=[(335,70)],s=[(106,165)],j=[(322,88),(290,200)]).items():
            cc,p=res[k]
            for q in pts: o+=list(rg[k][1].pt(p,q))
            o+=[np.degrees(p[2]),cc]
        out.append(o)
    return out
if __name__=='__main__':
    with Pool(4) as p: r=np.array(sum(p.map(block,[list(range(k,min(k+40,N))) for k in range(48,N,40)]),[]),float)
    r=np.r_[np.full((48,r.shape[1]),np.nan),r]
    np.savez(sys.argv[2],Uinc=r[:,:2],hrot=r[:,2],hcc=r[:,3],spine=r[:,4:6],scc=r[:,7],Linc=r[:,8:10],menton=r[:,10:12],rot=r[:,12],cc=r[:,13])
    q=lambda a:np.nanpercentile(a,[1,50,99],axis=0).round(2).tolist()
    print('head cc',q(r[:,3]),'jaw cc',q(r[:,13]),'Uinc',q(r[:,:2]),'Linc',q(r[:,8:10]),'spine',q(r[:,4:6]))
