import numpy as np,wave
B=[(80,200),(200,500),(500,1000),(1000,2000),(2000,3000),(3000,4500),(4500,7500),(7500,12000),(12000,20000)]
def go(f,B=B):
    w=wave.open(f); sr=w.getframerate(); x=np.frombuffer(w.readframes(w.getnframes()),'<i2').reshape(-1,w.getnchannels())[:,0].astype(float); n=int(.064*sr); h=np.hanning(n); X=np.array([np.abs(np.fft.rfft(h*x[i:i+n]))**2 for i in range(0,len(x)-n,n//4)]); fr=np.fft.rfftfreq(n,1/sr); e=X.sum(1)
    hi=X[:,(fr>4000)&(fr<7500)].sum(1); 
    for nm,m in (('loud half',e>np.percentile(e,50)),('quiet 5%',e<np.percentile(e,5)),('most hissy 10%',hi/e>np.percentile(hi/e,90))):
        S=X[m].mean(0); R=X[e>np.percentile(e,50)].mean(0).sum(); print(f.split('/')[-1][:24].ljust(25),nm.ljust(15),' '.join('%6.1f'%(10*np.log10(S[(fr>=a)&(fr<b)].sum()/R+1e-12)) for a,b in B))
for f in ('o1.wav','o2.wav'): go(f)
import glob
for k in '16': go(glob.glob('/mnt/project-files/ken-stevens-film/sparc against film/%s *.wav'%k)[0])
