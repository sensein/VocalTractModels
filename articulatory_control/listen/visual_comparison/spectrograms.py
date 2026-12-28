import numpy as np,wave,json,os
from scipy import signal
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def rd(f): w=wave.open(f); return np.frombuffer(w.readframes(w.getnframes()),'<i2').reshape(-1,w.getnchannels())[:,0].astype(float)/32768
D='/mnt/project-files/ken-stevens-film/'; F=rd('/tmp/film.wav'); W=D+'without smoothing/'; S=D+'sparc against film/'
R=[("Ken's original",None),('SPARC, from Ken\'s sound',S+'1 Ken, rebuilt by SPARC.wav'),('1  Our model, smoothed',W+'1 Smoothed fit (as before).wav'),('2  Our model, no smoothing',W+'2 Fit without smoothing.wav'),('3  Single film frames, no fit',W+'3 Single film frames, no fit.wav')]
seg=json.load(open('/mnt/project-files/articulatory-control/results/sentence_segments.json')); RG={1:(47.0,51.15),2:(52.05,55.75)}
def env(x): e=np.log(np.convolve(x**2,np.ones(320)/320,'same')[::16]+1e-6); return e-e.mean()
def cut(x,n):
    a,b=RG[n]; ref=F[int((a-46.9)*16000):int((b-46.9)*16000)]
    if x is None: return ref
    h=len(x)//2; off=0 if n==1 else h-8000; p=np.r_[np.zeros(16000),x[off:h+8000 if n==1 else None],np.zeros(16000*2)]; e=env(p); r=env(ref); c=[np.corrcoef(e[i:i+len(r)],r)[0,1] for i in range(0,len(e)-len(r))]; i=int(np.argmax(c)); print(n,'shift ms',i-1000,'fit %.2f'%max(c)); return p[i*16:i*16+len(ref)]
os.makedirs(D+'visual comparison',exist_ok=True); C={(k,n):cut(rd(f) if f else None,n) for k,f in R for n in (1,2)}
for n in (1,2):
    fig,ax=plt.subplots(6,1,figsize=(9,13),sharex=True,gridspec_kw=dict(height_ratios=[.22]+[1]*5,hspace=.24),facecolor='white'); a0=RG[n][0]
    for z in seg:
        if z[0]!=n: continue
        for q in ax: q.axvline(z[2]-a0,color='#2a78d6',lw=.5,alpha=.45)
        if not z[1].endswith('+') and z[3]-z[2]>.028: ax[0].text((z[2]+z[3])/2-a0,.35,z[1],ha='center',fontsize=12,color='#222')
    ax[0].axis('off'); ax[0].set_title('Sentence %d: the same moments in each version'%n,loc='left',fontsize=15,pad=10)
    for q,(k,_) in zip(ax[1:],R):
        x=C[k,n]; f,t,Z=signal.spectrogram(signal.lfilter([1,-.95],1,x),16000,'hann',96,80,1024,mode='psd'); L=10*np.log10(Z+1e-14); m=np.percentile(L,99.7); q.pcolormesh(t,f/1000,L,vmin=m-50,vmax=m,cmap='Greys',shading='auto',rasterized=True); q.set_ylim(0,7.5); q.set_yticks([0,2,4,6]); q.set_title(k,loc='left',fontsize=13); q.set_ylabel('kHz'); [q.spines[s].set_visible(False) for s in ('top','right')]
    ax[-1].set_xlabel('Seconds'); fig.savefig(D+'visual comparison/Sentence %d, sound.png'%n,dpi=130,bbox_inches='tight')
# average spectrum of vowels
V='aɪ ɪ ɛ ə ɑ i ɔ æ ʊ ʌ u oʊ'.split(); fig,ax=plt.subplots(figsize=(9,5.5)); col=['#111111','#2a78d6','#eb6834']; Q={}
for k,_ in R:
    P=0
    for n,p,a,b,*_ in seg:
        if n in(1,2) and p in V:
            y=C[k,n][int((a+.01-RG[n][0])*16000):int((b-.01-RG[n][0])*16000)]
            if len(y)>520: P=P+signal.welch(y,16000,nperseg=512,nfft=2048)[1]*len(y)
    fr=np.fft.rfftfreq(2048,1/16000); s=np.convolve(P,np.ones(20)/20,'same'); Q[k]=10*np.log10(s/s[fr<5000].sum())
for (k,_),c in zip([R[0],R[1],R[2]],col): ax.plot(fr/1000,Q[k],color=c,lw=2,label=k)
ax.set_xlim(0,6); ax.set_ylim(-70,-10); ax.legend(frameon=False,fontsize=12); ax.set_xlabel('kHz'); ax.set_ylabel('dB, relative to all energy below 5 kHz'); ax.set_title('Average spectrum of the vowels, both sentences',loc='left',fontsize=15); ax.grid(axis='y',color='#ddd',lw=.6); [ax.spines[s].set_visible(False) for s in('top','right')]
fig.savefig(D+'visual comparison/Vowels, average spectrum.png',dpi=130,bbox_inches='tight')
for a,b in ((80,200),(200,350),(350,500),(500,700),(700,1000),(1000,1500),(1500,2000),(2000,2600),(2600,3400),(3400,4500)): 
    j=(fr>=a)&(fr<b); print(a,b,' '.join('%6.1f'%(10*np.log10((10**(Q[k][j]/10)).sum())) for k,_ in R))
# valley depth: voiced-frame modulation at pitch
for k,_ in R:
    v=[]
    for n,p,a,b,*_ in seg:
        if n in(1,2) and p in V:
            y=C[k,n][int((a+.01-RG[n][0])*16000):int((b-.01-RG[n][0])*16000)]
            for i in range(0,len(y)-640,160):
                z=y[i:i+640]*np.hanning(640); r=np.fft.irfft(np.abs(np.fft.rfft(z,2048))**2)[:700]; w=np.fft.irfft(np.abs(np.fft.rfft(np.hanning(640),2048))**2)[:700]; r=r/r[0]/(w/w[0]+1e-3); v.append(r[90:250].max())
    print(k,'periodicity median %.3f'%np.median(v))
