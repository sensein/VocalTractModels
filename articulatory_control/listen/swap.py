import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/tmp'); sys.path.insert(0,'/root/blind'); ARGS=sys.argv[1:]; sys.argv=['x','none']
import numpy as np, pickle, subprocess, wave, json, zlib, base64, os
from scipy import signal, ndimage
from film.recognizer import *
SRR=16000; HOP=80; NF=1024
TX=__import__('json').load(open('/root/prac/sentences.json'))          # practice sentences, kept out of the repository until they are no longer needed for listening
FUNC=set('the a to of his her she he we you it is in on at and i did put'.split())
def score(jobs):
    """jobs: (key, x, ref phones)"""
    from multiprocessing import get_context
    with get_context('fork').Pool(4) as p: return p.map(one,jobs)
def one(a):
    k,x,ref=a; T=TX[k].lower().split(); C=[w not in FUNC for w in T]; W=words(x,SRR); S=sounds(x,SRR); K=np.array([right_sounds(ref,h) for h in S]).mean(0); return np.array([np.mean([right_words(T,h,C) for h in W]),sum(C),np.mean([right_words(T,h) for h in W]),len(T),K[0],K[1],len(ref)]),W[0]
def line(n,R): s=sum(r[0] for r in R); print(n.ljust(44),'content %4.1f/%d  all %4.1f/%d  sounds %5.1f, extra %4.1f, of %d'%tuple(s),flush=True); return s
def flite(text,voice='rms'):
    f=f'/tmp/fl_{os.getpid()}.wav'; o=subprocess.run(['flite','-voice',voice,'-psdur','-t',text,'-o',f],capture_output=True,text=True).stdout.split(); w=wave.open(f); x=np.frombuffer(w.readframes(10**8),'<i2')/32768; t=0; s=[]
    for q in o: p,e=q.split(':'); e=float(e); s.append((p.upper().replace('AX','AH'),t,e)); t=e
    return x,s
W=signal.get_window('hann',400)
def analyze(x,f0max=260):
    """Smooth spectrum (dB power, NF//2+1) and voicing every 5 ms."""
    n=len(x)//HOP; X=np.pad(x,(400,800)); E=np.zeros((n,NF//2+1)); V=np.zeros(n); L=np.zeros(n)
    for i in range(n):
        c=400+i*HOP; s=X[c-200:c+200]*W; P=abs(np.fft.rfft(s,NF))**2+1e-10; cp=np.fft.irfft(np.log(P)); q=36; cp[q:-q+1]=0; E[i]=np.fft.rfft(cp).real; s2=X[c-320:c+320]; s2=s2-s2.mean(); a=np.fft.irfft(abs(np.fft.rfft(s2*np.hanning(640),2048))**2); wa=np.fft.irfft(abs(np.fft.rfft(np.hanning(640),2048))**2); r=(a/np.maximum(wa,1e-9))[SRR//f0max:SRR//65]; V[i]=r.max()/(a[0]/wa[0]+1e-9); L[i]=10*np.log10((s2**2).mean()+1e-10)
    return E,ndimage.median_filter(V,3),L
def resyn(E,V,f0,seed=0):
    """Pulses at f0 or noise through the spectra."""
    n=len(E); N=n*HOP; ph=np.cumsum(np.interp(np.arange(N)/HOP,np.arange(n),f0)/SRR); pu=np.zeros(N); k=np.flatnonzero(np.diff(np.floor(ph))>0); pu[k]=np.sqrt(1/np.maximum(np.interp(k/HOP,np.arange(n),f0)/SRR,1e-3)); no=np.random.default_rng(seed).normal(size=N); y=np.zeros(N+NF); w=signal.get_window('hann',2*HOP)
    pu=np.pad(pu,(HOP,HOP)); no=np.pad(no,(HOP,HOP)); f=np.fft.rfftfreq(NF,1/SRR)
    for i in range(n):
        cp=np.fft.irfft(E[i]/2); cp[1:NF//2]*=2; cp[NF//2+1:]=0; H=np.exp(np.fft.rfft(cp)); v=1/(1+np.exp(-(V[i]-.5)/.05)); hi=1/(1+np.exp(-(f-3800)/300)); b=v*(1-.6*hi); a=slice(i*HOP,(i+2)*HOP); S=np.fft.rfft(pu[a]*w,NF)*np.sqrt(b)+np.fft.rfft(no[a]*w,NF)*np.sqrt(1-b); y[i*HOP:i*HOP+NF]+=np.fft.irfft(S*H)
    return y[HOP:HOP+N]/np.sqrt((W**2).sum())
def merged(seg):
    o=[]
    for p,a,b in seg:
        if p.endswith('+'): o[-1]=(o[-1][0],o[-1][1],b,a)
        else: o.append((p,a,b,None))
    return o
def tmap(seg,fs):
    """Time in the reference voice for each time in the model, sound by sound; releases are not matched separately."""
    m=merged(seg); ref=[ARPA[p] for p,*_ in m]; h=[s for s in fs if s[0]!='PAU']; P=align(ref,[s[0] for s in h]); i=j=0; kt=[]; pairs=[]
    for a,b,_ in P:
        if a and b: pairs.append((m[i],h[j]))
        i+=a is not None; j+=b is not None
    for q,r in pairs: kt+=[(q[1],r[1]),(q[2]-1e-3,r[2]-1e-3)]
    kt=np.array(sorted(kt)); return kt,ref
def load():
    D=pickle.load(open('/root/full/dev_g.pkl','rb')); R=pickle.load(open('/root/blind/test.pkl','rb')); D.update({l:r for l,r in zip('ABCDEFGH',R)}); return D
