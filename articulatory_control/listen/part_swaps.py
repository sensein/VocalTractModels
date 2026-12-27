from swap import *
from control.speak import pitch, VOW
D=load(); J={}
def add(n,k,x,ref): J.setdefault(n,[]).append((k,x,ref))
for k,r in D.items():
    seg=r['seg']; y=r['y']; ref=[ARPA[p] for p,*_ in merged(seg)]; fx,fs=flite(TX[k]); add('reference voice as it is',k,fx,ref); add('model as it is',k,y,ref)
    E,V,L=analyze(y); n=len(E); f0=pitch(seg,r['acc'],n+5)[:n]; kt,_=tmap(seg,fs); FE,FV,FL=analyze(fx); t=np.arange(n)*.005; ti=np.interp(t,np.r_[0,kt[:,0],n*.005],np.r_[max(kt[0,1]-kt[0,0],0),kt[:,1],len(fx)/SRR]); fi=np.clip(ti/.005,0,len(FE)-1); a=fi.astype(int); b=np.minimum(a+1,len(FE)-1); w=(fi-a)[:,None]; FE2=FE[a]*(1-w)+FE[b]*w; FV2=FV[a]*(1-w[:,0])+FV[b]*w[:,0]
    vw=[(p,x,z) for p,x,z in seg if p in VOW]; isv=np.zeros(n); ed=np.zeros(n)
    for p,x,z in vw: isv[(t>=x)&(t<z)]=1
    m=merged(seg)
    for q in m: ed[(abs(t-q[1])<.035)|(abs(t-q[2])<.035)]=1
    FE2+= (np.log((np.exp(E)*isv[:,None]).sum()/isv.sum())-np.log((np.exp(FE2)*isv[:,None]).sum()/isv.sum()))
    sm=lambda u:ndimage.gaussian_filter1d(u.astype(float),1.); mix=lambda u:(E*(1-sm(u))[:,None]+FE2*sm(u)[:,None],V*(1-sm(u))+FV2*sm(u))
    lab=lambda S:np.max([((t>=q[1]-.03)&(t<q[2]+.03)) for q in m if q[0] in S] or [np.zeros(n)],0)
    fin=np.max([((t>=q[1]-.05)&(t<q[2])) for i,q in enumerate(m) if q[0] in 'pbtdkg' and m[i-1][0] in VOW and (i==len(m)-1 or m[i+1][0] not in VOW)] or [np.zeros(n)],0)
    for nm,u in {'model through the vocoder':np.zeros(n),'reference spectra, model timing and pitch':np.ones(n),'reference consonants':1-isv,'reference vowels':isv,'reference near the borders of sounds':ed,'reference middles':1-ed,'reference stops':lab('pbtdkg'),'reference final stops':fin,'reference w l j':lab('wlj'),'reference s z sh h v th':lab('szʃhvð')}.items(): add(nm,k,resyn(*mix(u),f0),ref)
    # voice of the reference with the model's spectra
    Eg=E-E.mean(1,keepdims=True)*0; add('model spectra, reference voicing',k,resyn(E,FV2,f0),ref)
    lv=lambda A:np.log(np.exp(A).sum(1)); g=ndimage.gaussian_filter1d(np.clip(lv(FE2)-lv(E),-4,4),1.); add('model spectra, reference loudness',k,resyn(E+g[:,None],V,f0),ref); tl=lambda A:A[isv>0].mean(0); add('model spectra, reference mean spectrum',k,resyn(E+ndimage.gaussian_filter1d(tl(FE2)-tl(E),25),V,f0),ref)
pickle.dump(J,open('/root/prac/j1.pkl','wb'))
S={n:score(v) for n,v in J.items()}; pickle.dump(S,open('/root/prac/s1.pkl','wb'))
for n,v in S.items(): line(n,v)
