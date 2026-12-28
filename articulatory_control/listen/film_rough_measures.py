"""What leaving out the smoothing changes: quickness of closures in the tongue, and in SPARC's reading of the sound."""
import sys; sys.path[:0]=['/root/ac/listen','/root/ac']; import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from film_smoothness import *
import film.say as SAY; s=open('/root/prac/st_data.py').read(); exec(s[s.index('C0='):s.index('TR=list')].replace('C0=','C0=',1)) if False else None
src=s; ns=dict(np=np); a=src.index('def rays'); b=src.index('TR=list'); exec("C0=np.array([.3,-.8]); ANG=np.radians(np.linspace(205,38,13)); U=np.c_[np.cos(ANG),np.sin(ANG)]\n"+src[a:b],ns); rays,fillnan=ns['rays'],ns['fillnan']
H=pickle.load(open('/root/sp/roughf.out','rb')); T_={}
for i in (0,1):
    r=R[i]; t=r['t']; t3=float(SAY.Q_[i]['t0']); F=pickle.load(open(f'/root/prac/rough_frames_{i}.pkl','rb')); G=pickle.load(open(f'/root/prac/rough_fit_{i}_0_1.pkl','rb'))['fit']; tc=G['K']['case']['t0']+np.arange(len(G['P']))*.01 if len(G['P'])<600 else G['K']['case']['t0']+np.arange(len(G['P']))*.005
    for n,P in (('unsmoothed frames',F['single frames']['P']),('unsmoothed fit',G['P'])): X=fillnan(np.stack([rays(np.asarray(p,float)) for p in P])); T_[(n,i)]=np.stack([np.interp(t,tc,c) for c in X.T],1)
    for n in ('smoothed fit (file 6)','single frames','unsmoothed fit'): e=H[(n,i)]['ema']; T_[('heard '+n,i)]=np.stack([np.interp(t,t3+(np.arange(len(e))+.5)*.02,c) for c in e.T],1); T_[('loud '+n,i)]=np.interp(t,t3+np.arange(len(H[(n,i)]['loudness']))*.02,H[(n,i)]['loudness'].ravel()); T_[('pitch '+n,i)]=np.interp(t,t3+(np.arange(len(H[(n,i)]['pitch']))+.5)*.02,H[(n,i)]['pitch'].ravel())
pickle.dump(T_,open('/root/prac/rough_tracks.pkl','wb'))
def tr(n,i,l):
    if n in ('raw','picown','ken'): return track(i,n,l)
    a,c=LOC[l]; x=T_[(n,i)]
    if n.startswith('heard'): return x[:,c] if c is not None else -(x[:,9]-x[:,11])
    return x[:,a]
S2=['raw','picown','unsmoothed frames','unsmoothed fit','ken','heard smoothed fit (file 6)','heard single frames','heard unsmoothed fit']; Q={s:[] for s in S2}; W=[]
for i in (0,1):
    t=R[i]['t']
    for p,a,b in R[i]['seg']:
        if p not in EV or a-.12<t[0] or EV[p]=='lips': continue
        for up,(u,v) in ((True,(a-.12,a+.06)),(False,(b-.05,b+.15))): W.append((i+1,p,'closing' if up else 'opening',round(a,2))); [Q[s].append(ramp(tr(s,i,EV[p]),t,u,v,up)) for s in S2]
A=np.array([Q[s] for s in S2]); g=~np.isnan(A[:,:,0]).any(0); 
for ks,nm in (('kgtdnszl','all tongue'),('kg','k g'),('tdnszl','tip')): h=g&np.array([w[1] in ks for w in W]); print(nm,h.sum()); [print('   ',s.ljust(32),'%4.0f ms   size %.2f'%(np.median(A[j,h,0]),np.median(A[j,h,2]))) for j,s in enumerate(S2)]
for l in ('back','tip'): print(l,'share above 3 Hz',{s:round(float((lambda p:p[(f>=3)&(f<12)].sum()/p[f>0].sum())(sum(share(tr(s,i,l)) for i in (0,1)))),2) for s in S2}); print(l,'12 to 45 Hz share',{s:round(float((lambda p:p[(f>=12)].sum()/p[f>0].sum())(sum(share(tr(s,i,l)) for i in (0,1)))),3) for s in S2})
for n in ('smoothed fit (file 6)','single frames','unsmoothed fit'): print(n,'heard with Ken',round(float(np.mean([np.corrcoef(T_[('heard '+n,i)][ok(R[i]),c],R[i]['ref'][ok(R[i]),c])[0,1] for i in (0,1) for c in range(12)])),2),'intensity',[round(float(np.corrcoef(T_[('loud '+n,i)][ok(R[i])],R[i]['loud'][ok(R[i])])[0,1]),2) for i in (0,1)])
