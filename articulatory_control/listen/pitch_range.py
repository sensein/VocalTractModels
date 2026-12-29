import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); import pickle,numpy as np; from scipy import signal,ndimage
def f0(y,fs,lo=70,hi=260):
    """Pitch by autocorrelation, 10 ms steps; nan where there is no voice."""
    y=signal.resample_poly(np.asarray(y,float),8000//1000,int(fs)//1000); fs=8000; y=signal.sosfiltfilt(signal.butter(3,900,fs=fs,output='sos'),y); N=360; o=[]; E=np.sqrt(np.maximum(ndimage.uniform_filter1d(y**2,N),0))
    for i in range(0,len(y)-N,80):
        x=y[i:i+N]*np.hanning(N); a=np.fft.irfft(abs(np.fft.rfft(x,1024))**2)[:N]; w=np.hanning(N); aw=np.fft.irfft(abs(np.fft.rfft(w,1024))**2)[:N]; r=a/a[0]/(aw/aw[0]+1e-9); s=slice(fs//hi,fs//lo); k=np.argmax(r[s]-np.arange(s.stop-s.start)*.0008)+s.start; o.append(fs/k if r[k]>.6 and E[i+N//2]>.08*E.max() else np.nan)
    return np.array(o)
if __name__=='__main__':
    KK=pickle.load(open('/root/tts/kk.pkl','rb'))[220:]; st=lambda v:12*np.log2(v[~np.isnan(v)]/np.nanmedian(v)); 
    for n,L in (('michael',[(q['y'],24000) for q in KK if q['voice']=='am_michael']),('fenrir',[(q['y'],24000) for q in KK if q['voice']=='am_fenrir']),('film',[(x,fs) for _,x,fs in pickle.load(open('/root/cw/filmwin.in','rb'))]),('ours, rule 20% faster',[(r['y'],16000) for r in pickle.load(open('/root/prac/r100.pkl','rb')).values()])):
        F=[f0(*x) for x in L]; print(n.ljust(22),'median %.0f Hz'%np.nanmedian(np.concatenate(F)),'range within a sentence (10 to 90%%) %.1f semitones'%np.mean([np.subtract(*np.percentile(st(f),[90,10])) for f in F]),'voiced %.0f%%'%(100*np.mean(~np.isnan(np.concatenate(F)))),'fine movement %.2f st per 10 ms'%np.nanmean(np.concatenate([abs(np.diff(12*np.log2(f))) for f in F])))
    for k in ('d7','E'):
        a=[q for q in KK if q['key']==k and q['voice']=='am_michael'][0]; print(k,'voice',np.round(f0(a['y'],24000)[::6]).tolist()); print('  ours',np.round(f0(pickle.load(open('/root/prac/r100.pkl','rb'))[k]['y'],16000)[::6]).tolist())
