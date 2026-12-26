"""Audio events and formants for the film sound track."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from film.paths import DATA
import numpy as np, soundfile as sf
from scipy import signal
ITEMS=("hə'pɛ hə'tɛ hə'kɛ hə'pɑ hə'tɑ hə'kɑ hə'dɛ hə'nɛ hə'sɛ hə'zɛ hə'sɑ hɛp hɛt hɛk hɑp hɑt hɑk hə'ti hə'tɪ hə'tæ hə'tʊ hə'tu "
       "hə'tɛt hə'tɑt hə'tɛk hə'pɛn hi'di hi'dɑ hi'gi hi'gɑ i'ɑ").split()
def load(p=f'{DATA}/a.wav'):
    x,fs=sf.read(p); y=signal.resample_poly(x,1,4); return y,fs//4
def bands(y,fs,hop=.001):
    def env(lo,hi):
        s=signal.butter(4,[lo,hi],'band',fs=fs,output='sos'); z=signal.sosfiltfilt(s,y); w=int(.006*fs)|1
        e=np.convolve(z**2,signal.windows.hann(w)/signal.windows.hann(w).sum(),'same'); n=int(len(y)/fs/hop); return 10*np.log10(e[(np.arange(n)*hop*fs).astype(int)]+1e-12)
    return env(80,400),env(300,3000),env(2500,5300)
def lpc_formants(y,fs,t,win=.030,order=12,fmax=5000):
    """F1-F3 by autocorrelation LPC at time t; signal decimated to 10 kHz."""
    z=signal.resample(y[max(0,int((t-win)*fs)):int((t+win)*fs)],int(2*win*10000)); z=signal.lfilter([1,-.95],1,z); m=len(z)//2; h=int(win*5000)
    s=z[m-h:m+h]*np.hamming(2*h); r=np.correlate(s,s,'full')[len(s)-1:][:order+1]; r[0]*=1.0001
    from scipy.linalg import solve_toeplitz
    a=solve_toeplitz(r[:-1],r[1:]); q=np.roots(np.r_[1,-a]); q=q[q.imag>0]; f=np.angle(q)*10000/2/np.pi; b=-np.log(np.abs(q))*10000/np.pi
    k=(f>150)&(f<fmax)&(b<500); return np.sort(f[k])[:4]
