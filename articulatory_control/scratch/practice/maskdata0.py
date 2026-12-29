"""Common clock of 10 ms for plan, movement (SPARC's twelve channels, pitch, loudness), and hearing (cochleagram at 1 ms, ten steps to a patch)."""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']; import pickle,glob,os,numpy as np; import gennet3 as G; from coch import coch; from scipy import signal; from f0 import f0
SOUNDS=G.PH; NP=len(G.PH)*5+24+4
def plan(words,ed,n):
    """Each 10 ms: the sound with two neighbors on each side, stress and place, and how far it has come."""
    x=G.feats(words); X=np.zeros((n,NP),'float32'); t=(np.arange(n)+.5)*.01; i=np.searchsorted(ed,t)-1; ok=(i>=0)&(i<len(x)); X[ok,:x.shape[1]]=x[i[ok]]; a=ed[i[ok]]; b=ed[i[ok]+1]; X[ok,-4]=(t[ok]-a)/(b-a); X[ok,-3]=np.log(np.maximum(b-a,.02))+2.6; X[ok,-2]=1; X[:,-1]=np.where(t<ed[0],1,0); return X
def movement(e,l,y,n):
    """Twelve channels around the sentence's mean, pitch (semitones / 3 around the median, joined across voiceless parts), loudness (log10)."""
    T=(np.arange(len(e))+.5)*.02; t=(np.arange(n)+.5)*.01; f=f0(y,16000); tf=.0225+np.arange(len(f))*.01; ok=~np.isnan(f); st=signal.medfilt(np.clip(12*np.log2(f[ok]/np.median(f[ok])),-9,12),5); q=np.log10(l/np.percentile(l,95)+1e-3)
    return np.stack([np.interp(t,T,c-c.mean()) for c in e.T]+[np.interp(t,tf[ok],st)/3,np.maximum(np.interp(t,T,q),-2.5)],1).astype('float32'), np.median(f[ok])
def one(a):
    q,c=a; w,d,t0=G.lengths(q); ok=~np.isnan(d); d=np.where(ok,d,.06); ed=t0+np.r_[0,np.cumsum(d)]; y=signal.resample_poly(np.asarray(q['y'],float),2,3); n=min(int(ed[-1]*100)+12,len(y)//160); h=coch(y)[:n*10].reshape(n,480); m,fm=movement(np.asarray(c['ema']),np.asarray(c['loudness']),y,n); return dict(key=q.get('key'),v=q['voice'],w=w,ed=ed,d=d,plan=plan(w,ed,n).astype('float16'),m=m,h=h.astype('float16'),fm=fm)
if __name__=='__main__':
    from multiprocessing import get_context
    AU={}
    for a in range(3): AU.update({n:y for n,y,_,_ in pickle.load(open(f'/root/tts/audio_{a}.pkl','rb'))})
    E={k:c for f in glob.glob('/root/sp/ran.out')+glob.glob('/root/sp/nat.out')+glob.glob('/root/sp/more*.out') for k,c in pickle.load(open(f,'rb'))}; J=[]
    for i,q in list(enumerate(G.KK))[::4]:
        k=(q['voice'],q['key']) if 'key' in q else ('ran',i)
        if k in E and (q.get('y') is not None or i in AU): J.append((dict(q,y=q['y'] if q.get('y') is not None else AU[i]),E[k]))
    for f in sorted(glob.glob('/root/tts/more_[0-9].pkl')):
        for i,q in enumerate(pickle.load(open(f,'rb'))):
            if ('more',f[-5],i) in E: J.append((q,E[('more',f[-5],i)]))
    with get_context('spawn').Pool(1) as p: D=p.map(one,J,chunksize=8)
    pickle.dump(D,open('/root/prac/maskdata0.pkl','wb')); print(len(D),'sentences',round(sum(len(q['m']) for q in D)/6000,1),'minutes',sum(q['key'] is not None for q in D),'practice')
