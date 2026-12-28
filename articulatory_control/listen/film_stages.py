"""Where our model loses movement, pitch, or intensity. SPARC's reading of Ken's own sound is the reference. Stages: traced contour of single frames, the same smoothed, the model fitted to the picture, and SPARC's reading of the model's sound. One affine map per moment turns points into SPARC's channels, learned without the stretch it is tested on."""
import sys,pickle,numpy as np; from scipy import signal
R=pickle.load(open('/root/prac/st.pkl','rb')); S=R[:2]; NM='TDx TDy TBx TBy TTx TTy LIx LIy ULx ULy LLx LLy'.split(); ART=[('Tongue back',(0,1)),('Tongue blade',(2,3)),('Tongue tip',(4,5)),('Jaw (lower incisor)',(6,7)),('Upper lip',(8,9)),('Lower lip',(10,11))]; STG=['raw','smooth','picown','v3']
Z=np.concatenate([np.c_[r['picown'][:,15:],np.ones(len(r['t']))] for r in S]); Y=np.concatenate([r['smooth'][:,15:] for r in S]); B=np.linalg.lstsq(Z,Y,rcond=None)[0]          # the model's jaw and lip numbers in the film's units
Zv=np.concatenate([np.c_[r['v3'][:,15:],np.ones(len(r['t']))] for r in S]); Bv=np.linalg.lstsq(Zv,Y,rcond=None)[0]
for r in S: r['picown']=np.c_[r['picown'][:,:15],np.c_[r['picown'][:,15:],np.ones(len(r['t']))]@B]; r['v3']=np.c_[r['v3'][:,:15],np.c_[r['v3'][:,15:],np.ones(len(r['t']))]@Bv]
ok=lambda r:r['loud']>.1*np.percentile(r['loud'],95)
def learn(U,l=20.):          # U: list of (points, channels), same weight for each moment
    A=np.concatenate([a for a,_ in U]); C=np.concatenate([c for _,c in U]); m,s=A.mean(0),A.std(0); my=C.mean(0); X=(A-m)/s; W=np.linalg.solve(X.T@X+l*np.eye(X.shape[1]),X.T@(C-my)); g=C.std(0)/((X@W).std(0)+1e-9); return lambda x,keep=False:my+((x-m)/s@W)*(g if keep else 1.)
def maps(keep=False,shift=None,kinds=('raw','smooth')):
    """Every stage as channels. For each item and each half of a sentence, the map is learned on the rest."""
    P=[{} for _ in R]; blocks=[]
    for i,r in enumerate(R): n=len(r['t']); blocks+=[(i,np.arange(n)<n//2),(i,np.arange(n)>=n//2)] if i<2 else [(i,np.ones(n,bool))]
    fold=[blocks[i::8] for i in range(8)]
    for F in fold:
        out={}; [out.setdefault(i,np.zeros(len(R[i]['t']),bool)).__ior__(b) for i,b in F]; U=[]
        for i,r in enumerate(R):
            u=ok(r)&~signal.convolve(out.get(i,np.zeros(len(r['t']),bool)).astype(float),np.ones(41),'same').astype(bool) if i in out else ok(r)
            for k in kinds: U.append((r[k][u],r['ref'][u]))
        f=learn(U)
        for i,b in out.items():
            for k in STG:
                if k in R[i]: P[i].setdefault(k,np.zeros((len(b),12)))[b]=f(R[i][k],keep)[b]
    return P
c0=lambda x:x-x.mean(0)
cc=lambda a,b,w:np.array([np.corrcoef(a[w,j],b[w,j])[0,1] for j in range(a.shape[1])])
def lag(a,b,w,M=15):
    """How much later a is than b (ms), where the two channels of an articulator match best."""
    v=[]
    for d in range(-M,M+1): i=np.flatnonzero(w); i=i[(i+d>=0)&(i+d<len(a))]; x,y=c0(a[i+d]),c0(b[i]); v.append((x*y).sum()/np.sqrt((x**2).sum()*(y**2).sum()))
    k=int(np.argmax(v)); 
    if k in(0,2*M): return np.nan,max(v)
    p=.5*(v[k-1]-v[k+1])/(v[k-1]-2*v[k]+v[k+1]); return 10*(k-M+p),max(v)
def spec(a,b):
    """Size of a against b by frequency, and how well they go together (coherence)."""
    kw=dict(fs=100,nperseg=96,noverlap=72,detrend='linear'); f,X=signal.welch(b,**kw,axis=0); _,Y_=signal.welch(a,**kw,axis=0); _,C=signal.csd(b,a,**kw,axis=0); return f,X,Y_,C
if __name__=='__main__':
    P=maps(); PK=maps(keep=True); print('How well the affine map does on what it has not seen (correlation)'); 
    for k in ('raw','smooth'): print(k,'items %.2f sentences %.2f'%(np.mean([cc(P[i][k],R[i]['ref'],ok(R[i])).mean() for i in range(2,33)]),np.mean([cc(P[i][k],R[i]['ref'],ok(R[i])).mean() for i in (0,1)])))
    T={k:[P[i][k] for i in (0,1)] for k in STG}; T['heard picown']=[r['heard picown'] for r in S]; T['heard v3']=[r['heard v3'] for r in S]; TK={k:[PK[i][k] for i in (0,1)] for k in STG}|{k:T[k] for k in('heard picown','heard v3')}
    print('\ncorrelation with the reference, by articulator'); print(' '*14,' '.join(a[:11].rjust(12) for a,_ in ART))
    for k,v in T.items(): c=np.mean([cc(v[i],S[i]['ref'],ok(S[i])) for i in (0,1)],0); print(k.ljust(14),' '.join('%12.2f'%c[list(j)].mean() for _,j in ART),' all %.2f'%c.mean())
    sp=lambda x,j:np.sqrt((np.diff(x[:,list(j)],axis=0)**2).sum(1))
    print('\nfast movement: 90th percentile of speed against the reference (map that keeps the size)')
    for k,v in TK.items(): print(k.ljust(14),' '.join('%12.2f'%np.mean([np.percentile(sp(v[i],j),90)/np.percentile(sp(S[i]['ref'],j),90) for i in (0,1)]) for _,j in ART))
    print('\nsize by frequency against the reference: under 3, 3 to 6, 6 to 12 Hz | coherence')
    for k,v in TK.items():
        o=[]
        for _,j in ART:
            X=Y_=C=0
            for i in (0,1): f,a,b,c=spec(v[i][:,list(j)],S[i]['ref'][:,list(j)]); X=X+a;Y_=Y_+b;C=C+c
            q=[(f<3)&(f>0),(f>=3)&(f<6),(f>=6)&(f<12)]; o.append(' '.join('%.1f'%np.sqrt(Y_[m].sum()/X[m].sum()) for m in q)+'|'+' '.join('%.1f'%np.mean(abs(C[m])**2/(X[m]*Y_[m])) for m in q))
        print(k.ljust(14),'  '.join(o))
    print('\nlag of the best match, ms (later than the reference = positive), minus the mean over articulators in each piece; median and its error from pieces')
    rng=np.random.default_rng(0)
    def pieces(k):
        L=[]
        for i,r in enumerate(R):
            if k not in P[i] and k not in T: continue
            if i>1 and k not in P[i]: continue
            x=(T[k][i] if i<2 else P[i][k]); w=ok(r); n=len(w); cut=np.array_split(np.arange(n),4) if i<2 else [np.arange(n)]
            for u in cut:
                m=np.zeros(n,bool); m[u]=True; q=[lag(x[:,list(j)],r['ref'][:,list(j)],w&m) for _,j in ART]; L.append([a if b>.5 else np.nan for a,b in q])
        return np.array(L)
    for k in T:
        L=pieces(k); D=L-np.nanmean(L,1,keepdims=True); se=[np.std([np.nanmedian(x[rng.integers(0,len(x),len(x))]) for _ in range(300)]) if (~np.isnan(x)).sum()>2 else np.nan for x in D.T]; print(k.ljust(14),' '.join(('%.0f ± %.0f'%(m,s)).rjust(12) for m,s in zip(np.nanmedian(D,0),se)),' shared %.0f'%np.nanmedian(np.nanmean(L,1)),'pieces',(~np.isnan(L)).sum(0).tolist())
    pickle.dump(dict(P=P,PK=PK),open('/root/prac/st_map.pkl','wb'))
