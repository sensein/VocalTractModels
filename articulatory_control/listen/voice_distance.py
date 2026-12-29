"""Distances of a voice from Ken's own sound in the same sentence. Level of the whole is removed; both are lined up to within 40 ms, one shift for the sentence."""
import sys; sys.path[:0]=['/root/ac/listen','/root/ac']; from voice_metrics import *
_K={}
CLASS=dict(vowel=lambda p:p in VOWEL,s=lambda p:p in('s','ʃ'),nasal=lambda p:p=='n',stop=lambda p:p in('b','d','g'))
def feats(y,i):
    y=np.asarray(y,float); v=np.concatenate([y[int(a*16000):int(b*16000)] for p,a,b in spans(i,CLASS['vowel'])]); y=y/np.sqrt((v**2).mean()); E=coch(y); C=env(E,8.); lc=10*np.log10(C**2+1e-5)
    f=env(E,1.2); up=np.log(f[int(len(f)*.44):]+.02); q=up-ndimage.gaussian_filter1d(up,8/5.*2.5,axis=1)          # quick part of the upper channels: pulses and roughness
    r=dict(coch=lc,quick=np.array([q[:,int(200*(a+.2*(b-a))):int(200*(b-.2*(b-a)))].std(1).mean() for p,a,b in spans(i,CLASS['vowel'])]))
    for c in CLASS: r['bands '+c]=bands(y,i,CLASS[c])
    r['voice']={(n,k):x for k,(n,p,*x) in enumerate(voice(y,i))}; r['cpps']=cpps(np.concatenate([y[int(a*16000):int(b*16000)] for p,a,b in spans(i,CLASS['vowel'])])); return r
def ken(i):
    if i not in _K: _K[i]=feats(sent(i),i)
    return _K[i]
SC=dict(H1H2=0,A1P0=2,A1P1=3,A1A3=4,A1A4=5,F1=6,F2=8,B1=7)
def distance(y,i,clip=True):
    A,B=feats(y,i),ken(i); D={}; n=min(A['coch'].shape[1],B['coch'].shape[1]); t0=min(spans(i,lambda p:True),key=lambda s:s[1])[1]; t1=max(spans(i,lambda p:True),key=lambda s:s[2])[2]; k=np.arange(int(200*t0)+8,min(n,int(200*t1))-8)
    D['cochleagram, dB']=min(float(abs(A['coch'][:,k+s]-B['coch'][:,k]).mean()) for s in range(-8,9,2)); D['quick changes, upper bands']=float(abs(np.log(A['quick']/B['quick'])).mean())
    w=np.array([1,1,1,1,1,1,.6,.6])
    for c in CLASS: x=A['bands '+c]-B['bands '+c]; D['level by band, '+c]=float((abs(x)*w).sum()/w.sum())
    m=sorted(set(k[0] for k in A['voice'])&set(k[0] for k in B['voice'])); g=lambda V,n,j:np.nanmedian([v[j] for k,v in V.items() if k[0]==n])
    for nm,j in SC.items(): a=np.array([g(A['voice'],n,j) for n in m]); b=np.array([g(B['voice'],n,j) for n in m]); x=100*np.log(a/b) if nm in('F1','F2','B1') else a-b; D[nm]=float(np.nanmedian(abs(x))); D[nm+' bias']=float(np.nanmedian(x))
    D['cpps']=A['cpps']-B['cpps']; return D
def table(O):
    R={n:[distance(y,i) for i,y in enumerate(ys)] for n,ys in O.items()}; ks=list(next(iter(R.values()))[0]); print(' '*30,' '.join('%2d'%j+n[:6].rjust(7) for j,n in enumerate(R)))
    for k in ks: print(k.ljust(30),' '.join('%9.2f'%np.mean([d[k] for d in R[n]]) for n in R))
    return R
if __name__=='__main__':
    SW=pickle.load(open('/root/sp/swapfilm.pkl','rb')); T0=[(47.005,46.935),(52.1,52.03)]; pad=lambda i,x:np.r_[np.zeros(int((T0[i][0]-float(Q_[i]['t0']))*16000)),x,np.zeros(8000)]; L=[len(sent(i)) for i in (0,1)]; fit=lambda i,x:np.r_[pad(i,x),np.zeros(L[i])][:L[i]]
    O={n:[fit(i,SW[(('film',i),k)]) for i in (0,1)] for n,k in (('1 rebuilt',"Ken's own"),('2 pitch','our pitch'),('3 intensity','our intensity'),('4 movement','our movements'),('5 all','all ours'),('6 ours','our model itself'))}; table(O)
