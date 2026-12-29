"""Source against airway: Ken's voice source through our airway's filter, and ours through his. Both sounds are split frame by frame (20 ms, every 5) into a low-order source tilt and an all-pole filter (order 18, after the tilt is taken out). Leftover formants stay in the source, and a zero of the nose or of a side branch cannot be in the filter."""
import sys; sys.path[:0]=['/root/ac/listen','/root/ac']; from voice_distance import *
def split(y,p=18,w=480,h=80):
    y=np.r_[np.zeros(w),y,np.zeros(w)]; W=np.hanning(w+1)[:-1]; A=[]; G=[]; e=np.zeros(len(y)); 
    for k in range(0,len(y)-w,h):
        x=y[k:k+w]; g=lpc(x*1.+1e-9,1); a=lpc(signal.lfilter(g,[1.],x)+1e-9*np.random.default_rng(k).normal(size=w),p); A.append(a)
    return y,np.array(A)
def apply(y,A,inv,w=480,h=80):
    """Time-varying filter by overlapping frames (inverse filter), or by a running all-pole filter with slowly changing reflection (here: the nearest frame's coefficients, joined over 5 ms)."""
    n=len(y); o=np.zeros(n); W=np.hanning(2*h+1)[:-1]
    for k,a in enumerate(A):
        c=k*h+w//2; s=c-h; 
        if s-400<0 or c+h>n: continue
        x=y[s-400:c+h]; r=signal.lfilter(a,[1.],x) if inv else signal.lfilter([1.],a,x); o[s:c+h]+=(r[400:]*W)
    return o
def swap(src,flt):
    ys,As=split(src); yf,Af=split(flt); n=min(len(As),len(Af)); e=apply(ys,As[:n],True); z=apply(e,Af[:n],False); 
    q=lambda x:np.sqrt(ndimage.gaussian_filter1d(x**2,160)+1e-9); m=min(len(z),len(yf)); g=q(yf[:m])/q(z[:m]); return (z[:m]*np.clip(ndimage.gaussian_filter1d(g,80),0,50))[480:480+len(flt)]
if __name__=='__main__':
    R=pickle.load(open('/root/prac/parts.pkl','rb')); O={'Ken':[sent(i) for i in (0,1)],'ours, no filter':[R[('new voice',i)]['raw'] for i in (0,1)]}; k,o=O['Ken'],O['ours, no filter']
    O["Ken's source, our airway"]=[swap(k[i],o[i]) for i in (0,1)]; O["our source, Ken's airway"]=[swap(o[i],k[i]) for i in (0,1)]; O['Ken, split and joined']=[swap(k[i],k[i]) for i in (0,1)]; O['ours before (file 6)']=[R[('as before',i)]['y'] for i in (0,1)]; pickle.dump(O,open('/root/prac/srcswap.pkl','wb')); table({n:v for n,v in O.items() if n!='Ken'})
