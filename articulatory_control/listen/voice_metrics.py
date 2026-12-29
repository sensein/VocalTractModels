"""Measures of a voice against Ken's film sound, in the same sentence at the same times (16 kHz). Level is removed where it is not the subject."""
import sys; sys.path[:0]=['/root/ac/listen','/root/ac']; from voice_parts import *; from scipy import signal,ndimage
from scipy.linalg import solve_toeplitz
sent=FS.sent; VOWEL=FS.VOWELS; FR=160; N=512
FC=700/2.5*(10**(np.linspace(2595*np.log10(1+60/700),2595*np.log10(1+7600/700),64)/2595)-1)*2.5
def spans(i,f):
    t0=float(Q_[i]['t0']); return [(p,a-t0,b-t0) for p,a,b in SEG[i] if f(p) and a-t0>0]
def ltas(y,i,f):
    """Average spectrum (dB, 1/6 octave) over the middles of the sounds chosen."""
    S=0
    for p,a,b in spans(i,f):
        m=int(16000*(a+.2*(b-a))),int(16000*(b-.2*(b-a))); x=y[m[0]:m[1]]
        if len(x)>400: g,q=signal.welch(x,16000,nperseg=min(N,len(x)),nfft=2048); S=S+q*len(x)
    return g,S
BANDS=[(80,250),(250,500),(500,1000),(1000,2000),(2000,3000),(3000,4500),(4500,6000),(6000,7800)]
def bands(y,i,f): g,S=ltas(y,i,f); return np.array([10*np.log10(S[(g>=a)&(g<b)].mean()) for a,b in BANDS])
NCH=[64]; NF=[25]
def coch(y,rate=200):
    """Cochleagram: 64 gammatone channels, envelope, compressed; frames at rate."""
    O=[]
    for c in 60*np.exp(np.linspace(0,np.log(7000/60),NCH[0])): b,a=signal.gammatone(c,'iir',fs=16000); e=np.maximum(signal.lfilter(b,a,y),0.); O.append(e)
    return np.array(O)
def env(E,sig): return ndimage.gaussian_filter1d(E,sig*16,axis=1)[:,::80]          # sig in ms
def pulses(x,f0,t0,t1,h=(1,)):
    """Level of harmonics (dB) in a window, by projection."""
    a,b=int(t0*16000),int(t1*16000); s=x[a:b]*np.hanning(b-a); n=np.arange(b-a)/16000; return [20*np.log10(2*abs((s*np.exp(-2j*np.pi*f0*k*n)).sum())/np.hanning(b-a).sum()+1e-12) for k in h]
def lpc(x,p=18):
    x=x*np.hanning(len(x)); r=np.correlate(x,x,'full')[len(x)-1:len(x)+p]; r[0]*=1+1e-6; return np.r_[1,-solve_toeplitz(r[:p],r[1:p+1])]
def formants(x,p=18):
    a=lpc(signal.lfilter([1,-.97],[1],x),p); z=np.roots(a); z=z[z.imag>.01]; f=np.angle(z)*16000/2/np.pi; b=-np.log(abs(z))*16000/np.pi; k=np.argsort(f); return f[k],b[k]
def cpps(x):
    """Prominence of the voice's period in the cepstrum, dB."""
    v=[]
    for k in range(0,len(x)-800,160):
        s=x[k:k+800]
        if (s**2).mean()<.01*(x**2).mean(): continue
        L=20*np.log10(abs(np.fft.rfft(s*np.hanning(800),2048))+1e-9); c=np.fft.irfft(L); q=np.arange(len(c)); u=(q>16000/250)&(q<16000/75); w=np.polyfit(q[u],c[u],1); j=q[u][np.argmax(c[u])]; v.append(c[j]-np.polyval(w,j))
    return float(np.median(v))
def f0of(i):
    q=Q_[i]; return FS.f0s(q,len(q['x']))
def voice(y,i):
    """Per vowel: H1-H2, H1 against the first formant's strongest harmonic, A1-P0 (nasality: P0 is the strongest harmonic at 200 to 350 Hz), A1-P1 (at 950 Hz), A1-A3, and the first formant's bandwidth."""
    F=f0of(i); R=[]; seg=SEG[i]; t0=float(Q_[i]['t0'])
    for n,(p,a,b) in enumerate(seg):
        if p not in VOWEL or a-t0<0 or b-a<.05: continue
        m=.5*(a+b)-t0; f=F[int((m-.0)/.005)]
        for d in (-.012,0,.012):
            s=y[int(16000*(m+d-.02)):int(16000*(m+d+.02))]
            if len(s)<600: continue
            best=max(np.linspace(.94,1.06,NF[0])*f,key=lambda g:sum(pulses(y,g,m+d-.025,m+d+.025,(1,2,3,4)))); H=np.array(pulses(y,best,m+d-.025,m+d+.025,range(1,int(4000/best)))); hf=best*np.arange(1,len(H)+1); fr,bw=formants(s); k=(bw<500)&(fr>230); fr,bw=fr[k],bw[k]
            if len(fr)<3: continue
            top=lambda a_,b_:H[(hf>=a_)&(hf<b_)].max() if ((hf>=a_)&(hf<b_)).any() else np.nan
            A1=top(fr[0]-1.0*best,fr[0]+1.0*best); R.append((n,p,H[0]-H[1],H[0]-A1,A1-top(180,360),A1-top(850,1080),A1-top(2200,3000),A1-top(3000,3900),fr[0],bw[0],fr[1],bw[1],fr[2],bw[2]))
    return R
VN=['H1-H2','H1-A1','A1-P0','A1-P1','A1-A3','A1-A4','F1','B1','F2','B2','F3','B3']
if __name__=='__main__':
    R=pickle.load(open('/root/prac/parts.pkl','rb')); O={'Ken':[sent(i) for i in (0,1)]}; SW=pickle.load(open('/root/sp/swapfilm.pkl','rb'))
    for n in dict.fromkeys(k[0] for k in R): O[n]=[R[(n,i)]['raw'] for i in (0,1)]
    O['as before, filtered (file 6)']=[R[('as before',i)]['y'] for i in (0,1)]
    print('Vowels, dB by band against the whole, minus Ken',BANDS)
    for f,nm in ((lambda p:p in VOWEL,'vowels'),(lambda p:p in('s','ʃ'),'s'),(lambda p:p=='n','n')):
        ref=None; print(nm)
        for n,ys in O.items():
            b=np.mean([bands(y,i,f) for i,y in enumerate(ys)],0); lv=np.mean([10*np.log10(np.mean([np.mean(y[int(a*16000):int(b_*16000)]**2) for p,a,b_ in spans(i,lambda p:p in VOWEL)])) for i,y in enumerate(ys)]); b=b-lv; ref=b if ref is None else ref; print(' ',n.ljust(30),np.round(b if n=='Ken' else b-ref,1))
    K=[{(q[0],j):q for j,q in enumerate(voice(O['Ken'][i],i))} for i in (0,1)]
    print('voice, median over vowels'.ljust(32),VN)
    for n,ys in O.items(): V=np.array([q[2:] for i in (0,1) for q in voice(ys[i],i)]); print(n.ljust(32),np.round(np.nanmedian(V,0),1),'cpps',round(np.mean([cpps(np.concatenate([y[int(a*16000):int(b*16000)] for p,a,b in spans(i,lambda p:p in VOWEL)])) for i,y in enumerate(ys)]),2))
