"""Texture of voices, measured the same way for people and for the model: variation from cycle to cycle, how alike neighboring cycles are in each band, high frequencies, and fast changes of level."""
import sys; sys.path.insert(0,'/root/prac'); import numpy as np,pickle,glob; from scipy import signal; from f0 import f0
FS=16000; B=[(80,1000),(1000,2500),(2500,4500),(4500,7600)]; SOS=[signal.butter(4,b,'band',fs=FS,output='sos') for b in B]
def measure(y,fs=FS):
    y=np.asarray(y,float); y=y if fs==FS else signal.resample_poly(y,FS,fs); y=y/np.sqrt((y**2).mean()); F=f0(y,FS); lo=signal.sosfiltfilt(SOS[0],y); X=[signal.sosfiltfilt(s,y) for s in SOS]; T=[];A=[];C=[[] for _ in B]; res=dict()
    ok=~np.isnan(F)
    for i in np.flatnonzero(ok[1:-1]&ok[:-2]&ok[2:])+1:          # steady voice only
        if abs(np.log(F[i+1]/F[i-1]))>.06: continue
        c=int(i*80*2+360); P=int(round(FS/F[i])); 
        if c+3*P>=len(y) or c<P: continue
        def step(a,p):          # best lag near p, with parabolic interpolation, over one period
            r=[]; w=lo[a:a+p]
            for l in range(int(.94*p),int(1.06*p)+2): v=lo[a+l:a+l+p]; r.append((w@v)/np.sqrt((w@w)*(v@v)+1e-12))
            k=int(np.argmax(r)); 
            if k in (0,len(r)-1): return None
            d=.5*(r[k-1]-r[k+1])/(r[k-1]-2*r[k]+r[k+1]); return int(.94*p)+k+d,r[k]
        s1=step(c,P); 
        if s1 is None or s1[1]<.8: continue
        s2=step(c+int(round(s1[0])),P)
        if s2 is None or s2[1]<.8: continue
        T.append(abs(s1[0]-s2[0])/s1[0]); e=[np.sqrt((lo[c+int(round(q)):c+int(round(q))+P]**2).mean()) for q in (0,s1[0],s1[0]+s2[0])]; A.append(abs(e[0]-2*e[1]+e[2])/2/np.mean(e))
        l=int(round(s1[0])); 
        for j,x in enumerate(X): a=x[c:c+P]; best=max((a@x[c+l+u:c+l+u+P])/np.sqrt((a@a)*(x[c+l+u:c+l+u+P]@x[c+l+u:c+l+u+P])+1e-12) for u in (-1,0,1)); C[j].append(best)
    S=lambda x:20*np.log10(np.sqrt((x**2).mean())+1e-9); vo=np.repeat(ok,160)[:len(y)]; vo=np.r_[np.zeros(180,bool),vo][:len(y)]; vo=np.r_[vo,np.zeros(len(y)-len(vo),bool)]; E=signal.convolve(y**2,np.ones(320)/320,'same'); so=(E>E.max()*1e-3)&~vo
    env=[np.sqrt(signal.sosfiltfilt(signal.butter(2,60,fs=FS,output='sos'),x**2).clip(1e-9)) for x in X]; 
    return dict(jitter=100*np.median(T) if T else np.nan,shimmer=100*np.median(A) if A else np.nan,**{f'alike{j+1}':np.median(c) if c else np.nan for j,c in enumerate(C)},high_voiced=S(X[3][vo])-S(X[0][vo]),mid_voiced=S(X[2][vo])-S(X[0][vo]),high_noise=S(X[3][so])-S(y[so]) if so.sum()>800 else np.nan,**{f'swing{j+1}':np.std(20*np.log10(e[E>E.max()*1e-3])) for j,e in enumerate(env)},odd_len=100*np.mean(np.array(T)>.04) if T else np.nan,odd_amp=100*np.mean(np.array(A)>.12) if A else np.nan,**breaks(F),**jumps(y),**source(y,F),n=len(T))
def source(y,F):
    """First against second harmonic, slope from the first to those near 2 kHz (dB), and how far the level falls and rises within a cycle in the lowest band."""
    h=[];sl=[];p=[]; x=signal.sosfiltfilt(SOS[0],y); e=10*np.log10(np.convolve(x**2,np.ones(32)/32,'same')+1e-6)
    for i in np.flatnonzero(~np.isnan(F))[::2]:
        c=int(i*160); w=y[c:c+720]
        if len(w)<720: continue
        X=20*np.log10(abs(np.fft.rfft(w*np.hanning(720),8192))+1e-6); f=np.fft.rfftfreq(8192,1/16000); g=lambda a,b:X[(f>=a)&(f<=b)].max(); f0_=F[i]; h.append(g(.8*f0_,1.2*f0_)-g(1.8*f0_,2.2*f0_)); sl.append(g(.8*f0_,1.2*f0_)-g(1700,2300)); q=e[c:c+int(2.2*16000/f0_)]; p.append(q.max()-q.min())
    return dict(h1h2=np.median(h),slope=np.median(sl),pulse=np.median(p)) if h else dict(h1h2=np.nan,slope=np.nan,pulse=np.nan)
def breaks(F):
    """Per second of voice: jumps of the pitch by more than 12% in 10 ms, and starts of voicing."""
    ok=~np.isnan(F); d=abs(np.diff(np.log(np.where(ok,F,1.)))); j=(d>.12)&ok[1:]&ok[:-1]; return dict(pjump=j.sum()/max(ok.sum()*.01,.01),starts=(ok[1:]&~ok[:-1]).sum()/max(len(F)*.01,.01))
def jumps(y):
    """How suddenly the level changes: dB within 4 ms, 99th percentile where there is sound, in the lowest and the third band; and how spiky the top band is."""
    o={}
    for j,nm in ((0,'jump1'),(2,'jump3')): x=signal.sosfiltfilt(SOS[j],y); e=10*np.log10(np.convolve(x**2,np.ones(64)/64,'same')+1e-7)[::16]; d=abs(e[4:]-e[:-4]); g=np.maximum(e[4:],e[:-4])>e.max()-30; o[nm]=np.percentile(d[g],99)
    x=signal.sosfiltfilt(SOS[3],y); w=np.sqrt(np.convolve(x**2,np.ones(800)/800,'same'))+1e-4; o['spike4']=np.percentile(abs(x)/w,99.9); return o
KEYS=('odd_len','odd_amp','pjump','starts','jitter','shimmer','alike1','alike2','alike3','alike4','mid_voiced','high_voiced','jump1','h1h2','slope','pulse','n')
def table(S):
    print(' '*22,' '.join(a[-8:].rjust(8) for a in KEYS))
    for n,L in S.items():
        m=[measure(*x) for x in L]; print(n[:22].ljust(22),' '.join('%8.2f'%np.nanmean([q[a] for q in m]) if a!='n' else '%8d'%sum(q[a] for q in m) for a in KEYS))

def head(): pass
