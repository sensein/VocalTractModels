import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
import pickle, numpy as np; from scipy import signal, ndimage
from vt import maeda, timedomain as td; from film.say import ANL,TA,LC,band; from control.speak import finish
BR=23; NOSE=(td.NOSE_A,td.NOSE_L)
def wallgrow(q):
    """Air pushed by the moving walls, cm^3/s per tube."""
    A=np.maximum(q['A'],0); L=q['L']; return np.gradient(ndimage.gaussian_filter1d(A*L,1.,axis=0),.005,axis=0)
def case(a):
    q,which=a; nose=q['nose'] or NOSE; T=len(q['A']); post=band if q['post']=='band' else finish
    kw=dict(par=q['par'],seed=q['seed'],grow=q['grow'],nose=q['nose'],full=True); y,o=td.synth(q['A'],q['L'],q['ps'],q['ct'],q['ga'],q['vel'],ANL,TA,LC,**kw)
    if which=='ours': return post(y)
    g=np.maximum(signal.resample_poly(o[:,5],1,9),0); n=int((T-1)*.005*16000); g=np.r_[g,np.full(max(n-len(g),0),g[-1])][:n]
    if which=='VTsynth, our folds': return maeda.synth(q['A'],q['L'],q['ps'],g,q['vel'],nose)
    if which=='VTsynth':
        fs=10000; n=int((T-1)*.005*fs); t=np.arange(n)/fs; tc=np.arange(T)*.005; ga=np.interp(t,tc,q['ga']); f0=np.interp(t,tc,np.asarray(q['f0'])[:T] if len(q['f0'])>=T else np.r_[q['f0'],np.full(T-len(q['f0']),q['f0'][-1])]); ap=.2*np.clip(1-(ga-.045)/.1,0,1); ag=np.maximum(ga-.045,0)+maeda.fant(f0,ap,fs); return signal.resample_poly(maeda.synth(q['A'],q['L'],q['ps'],ag,q['vel'],nose,fs=fs,wallrad=0),8,5)
def match(Y,R):
    """One fixed filter for a synthesizer, so that its average spectrum equals that of the reference versions."""
    P=lambda S:ndimage.gaussian_filter1d(np.log(sum(signal.welch(s/s.std(),16000,nperseg=512)[1] for s in S)+1e-12),4); d=np.clip((P(R)-P(Y))/2,-3.5,3.5); h=signal.firwin2(513,np.linspace(0,1,257),np.exp(d)*np.r_[0,np.ones(256)]); return [signal.fftconvolve(y,h,'same') for y in Y]
def noisy(x,snr,seed):
    """Noise with the long-term spectrum of the voice itself."""
    x=x/x.std(); f,P=signal.welch(x,16000,nperseg=512); h=signal.firwin2(513,f/8000,np.sqrt(P/P.max())); n=signal.fftconvolve(np.random.default_rng(seed).normal(size=len(x)+512),h,'valid'); n=n[:len(x)]; e=signal.fftconvolve(x**2,np.hanning(480),'same'); s=np.sqrt((x[e>e.max()*.01]**2).mean()); return x+n/n.std()*s*10**(-snr/20)
def var(a):
    """ours with changed constants, or VTsynth with changed settings"""
    q,kind,par=a; nose=q['nose'] or NOSE; T=len(q['A']); post=band if q['post']=='band' else finish
    if kind=='ours':
        par=dict(par); f=par.pop('_f',None); q2=f(q) if f else q; y=td.synth(q2['A'],q2['L'],q2['ps'],q2['ct'],q2['ga'],q2['vel'],ANL,TA,LC,par={**(q['par'] or {}),**par},seed=q['seed'],grow=q2['grow'],nose=q['nose']); return post(y)
    par=dict(par); fs=par.pop('fs',10000); amp=par.pop('ap',.2); n=int((T-1)*.005*fs); t=np.arange(n)/fs; tc=np.arange(T)*.005; ga=np.interp(t,tc,q['ga']); f=np.asarray(q['f0']); f=f[:T] if len(f)>=T else np.r_[f,np.full(T-len(f),f[-1])]; f0=np.interp(t,tc,f); ap=amp*np.clip(1-(ga-.045)/.1,0,1); ag=np.maximum(ga-.045,0)+maeda.fant(f0,ap,fs); y=maeda.synth(q['A'],q['L'],q['ps'],ag,q['vel'],nose,fs=fs,**{**dict(wallrad=0),**par}); return y if fs==16000 else signal.resample_poly(y,16000//2000,fs//2000)
def sweep(VAR,out,base='/root/prac/v1.pkl',kinds=('prac','film','item'),ref='ours'):
    from multiprocessing import get_context
    R=[r for r in pickle.load(open('/root/prac/inputs.pkl','rb')) if r[0] in kinds]; k0,V0=pickle.load(open(base,'rb')); B=[V0[ref][k0.index((k,n))] for k,n,_ in R]
    with get_context('fork').Pool(4) as p: Y=p.map(var,[(q,kd,pr) for kd,pr in VAR.values() for _,_,q in R],chunksize=2)
    N=len(R); V={w:Y[i*N:(i+1)*N] for i,w in enumerate(VAR)}; V={w:match(v,B) if VAR[w][0]!='ours' else v for w,v in V.items()}; pickle.dump(([(k,n) for k,n,_ in R],V),open(out,'wb'))
