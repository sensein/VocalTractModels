"""Cochleagram: gammatone-like bands on an ERB scale, envelope at 1 ms steps, compressed. Below 1 kHz the envelope keeps single cycles of the voice."""
import numpy as np; from scipy import signal
NB=48; F=lambda n=NB,lo=70.,hi=7600.:(lambda e:(10**(e/21.4)-1)/.00437)(np.linspace(21.4*np.log10(1+.00437*lo),21.4*np.log10(1+.00437*hi),n))
FS=16000; CF=F(); L=1024; _t=np.arange(L)/FS; _g=np.stack([_t**3*np.exp(-2*np.pi*1.019*24.7*(4.37*c/1000+1)*_t)*np.exp(2j*np.pi*c*_t) for c in CF]); _g/=abs(np.fft.fft(_g,8192)).max(1)[:,None]
def coch(y,fs=FS):
    y=np.asarray(y,float); y=y if fs==FS else signal.resample_poly(y,2,3) if fs==24000 else signal.resample_poly(y,FS,fs); a=y[abs(y)>.02*abs(y).max()]; y=y/np.sqrt((a**2).mean()); n=len(y); N=int(2**np.ceil(np.log2(n+L))); Z=np.fft.ifft(np.fft.fft(y,N)[None]*np.fft.fft(_g,N))[:,:n]; e=abs(Z)          # Hilbert envelope of each band
    e=signal.sosfilt(signal.butter(2,400,fs=FS,output='sos'),e,axis=1)[:,::16].clip(1e-4); return np.log(e+3e-3).T.astype('float32')          # ms x bands
if __name__=='__main__':
    import pickle,time; q=pickle.load(open('/root/tts/kk.pkl','rb'))[0]; t=time.time(); c=coch(q['y'],24000); print(c.shape,time.time()-t,c.min(),c.max(),c.std())
