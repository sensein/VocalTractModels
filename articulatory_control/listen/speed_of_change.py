"""How fast the sound changes: the model's versions, the natural voice, and the film. Spectral change of mel cepstra c1 to c12, 5 ms steps, and share of fast modulation."""
import pickle,numpy as np; from scipy import signal
def feat(y,fs):
    y=np.asarray(y,float); g=np.gcd(int(fs),11025); y=signal.resample_poly(y,11025//g,int(fs)//g); H=55; N=256; w=np.hamming(N); X=abs(np.fft.rfft(np.array([y[i:i+N]*w for i in range(0,len(y)-N,H)]),512))**2; m=lambda f:2595*np.log10(1+f/700); e=np.linspace(m(100),m(5000),28); F=m(np.fft.rfftfreq(512,1/11025)); B=np.array([np.clip(np.minimum((F-e[i])/(e[i+1]-e[i]),(e[i+2]-F)/(e[i+2]-e[i+1])),0,None) for i in range(26)]); L=10*np.log10(X@B.T+1e-12); E=10*np.log10(X.sum(1)+1e-12); on=E>E.max()-35; a,b=np.flatnonzero(on)[[0,-1]]; L=np.maximum(L,L.max()-55)[a:b+1]; from scipy.fft import dct; return dct(L,norm='ortho',axis=1)[:,1:13]
def meas(y,fs):
    C=feat(y,fs); D=np.linalg.norm(C[4:]-C[:-4],axis=1)/20; Z=(C-C.mean(0))*np.hanning(len(C))[:,None]; P=(abs(np.fft.rfft(Z,2048,axis=0))**2).sum(1); f=np.fft.rfftfreq(2048,.005*11025/11025*(55/11025/.005)); return np.mean(D),np.percentile(D,90),100*P[(f>=8)&(f<25)].sum()/P[(f>=1)&(f<25)].sum(),len(C)*55/11025
KK=[q for q in pickle.load(open('/root/tts/kk.pkl','rb'))[220:]]; S={'natural voice (Kokoro)':[(q['y'],24000) for q in KK],'film, two sentences':[(x,fs) for _,x,fs in pickle.load(open('/root/cw/filmwin.in','rb'))]}
for n,f in (('1 rule, slow','r125'),('2 rule, 20% faster','r100'),('rule, 36% faster','r080'),("3 natural lengths",'vl'),('4 controller','ct4')): S[n]=[(r['y'],16000) for r in pickle.load(open(f'/root/prac/{f}.pkl','rb')).values()]
print('change dB/ms: mean, fastest tenth | share of modulation 8 to 25 Hz % | seconds')
for n,L in S.items(): print(n.ljust(26),np.mean([meas(*x) for x in L],0).round(2))
