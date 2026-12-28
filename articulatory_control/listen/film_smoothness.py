"""Where movement becomes smooth: single frames, trace, model fit, affine map, and SPARC. Measures that don't depend on the size of a mouth: how long a closing or opening movement takes (20 to 80% of its own size), and the share of movement above 3 Hz."""
import sys; sys.path.insert(0,'/root/ac/listen'); from film_stages import *
KEEP=pickle.load(open('/root/prac/st_map.pkl','rb')); P,PK=KEEP['P'],KEEP['PK']; LOC=dict(back=(6,1),tip=(14,5),lips=(17,None),jaw=(16,7)); SG=dict(back=1,tip=1,lips=-1,jaw=1)
def track(i,st,l):
    a,c=LOC[l]
    if st in ('raw','smooth','picown','v3'): return R[i][st][:,a]*SG[l]
    x=R[i]['ref'] if st=='ken' else R[i]['heard picown'] if st=='heard' else PK[i]['raw'] if st=='map raw' else PK[i]['picown']
    return x[:,c] if c is not None else -(x[:,9]-x[:,11])
STS=['raw','smooth','picown','map raw','map picown','ken','heard']
def share(x): x=x-x.mean(); f,p=signal.welch(x,fs=100,nperseg=96,noverlap=72,detrend='linear'); return p
f=np.fft.rfftfreq(96,.01)
print('share of movement (variance) from 3 to 12 Hz'); print(' '*8,' '.join(s.rjust(10) for s in STS))
for l in LOC: print(l.ljust(8),' '.join('%10.2f'%(lambda p:p[(f>=3)&(f<12)].sum()/p[f>0].sum())(sum(share(track(i,s,l)) for i in (0,1))) for s in STS))
def ramp(x,t,a,b,up):
    """Duration from 20 to 80% of the largest rise (or fall) between a and b, and the time of its middle."""
    m=(t>=a)&(t<=b); z=x[m] if up else -x[m]; q=t[m]; hi=int(np.argmax(z)) if up else None; best=(0,0,0)
    lo=0
    for k in range(len(z)):
        if z[k]<z[lo]: lo=k
        if z[k]-z[lo]>best[0]: best=(z[k]-z[lo],lo,k)
    d,i,j=best
    if d<.4*np.std(x)*2: return np.nan,np.nan,np.nan
    g=lambda h:np.interp(h,np.maximum.accumulate(z[i:j+1])+1e-9*np.arange(j-i+1),q[i:j+1]); u,v=g(z[i]+.2*d),g(z[i]+.8*d); return 1000*(v-u),g(z[i]+.5*d),d/np.std(x)
EV={'k':'back','g':'back','t':'tip','d':'tip','n':'tip','s':'tip','z':'tip','l':'tip','p':'lips','b':'lips','v':'lips'}; T={s:[] for s in STS}; W=[]
for i in (0,1):
    t=R[i]['t']; sg=R[i]['seg']
    for n,(p,a,b) in enumerate(sg):
        if p not in EV or a-.12<t[0]: continue
        l=EV[p]
        for up,(u,v) in ((True,(a-.12,a+.06)),(False,(b-.05,b+.15))):
            q=[ramp(track(i,s,l),t,u,v,up) for s in STS]; W.append((i+1,p,'closing' if up else 'opening')); [T[s].append(x) for s,x in zip(STS,q)]
A=np.array([T[s] for s in STS]); g=~np.isnan(A[:,:,0]).any(0); print('\nduration of closing and opening movements (20 to 80%), ms, median of',g.sum(),'clear in every stage'); print(' '*8,' '.join(s.rjust(10) for s in STS)); print(' '*8,' '.join('%10.0f'%x for x in np.median(A[:,g,0],1)))
for ks,nm in (('kg','k g'),('tdnszl','tip'),('pbv','lips')): h=g&np.array([w[1] in ks for w in W]); print(nm.ljust(8),' '.join('%10.0f'%x for x in np.median(A[:,h,0],1)),' n',h.sum())
r_=np.array([R[i]['raw'][(R[i]['loud']<.03*np.percentile(R[i]['loud'],95))] for i in ()]); 
print('size of the same movements over the spread of the track'); print(' '*8,' '.join('%10.2f'%x for x in np.median(A[:,g,2],1)))
print('one point for each channel, no regression over many points: correlation with SPARC of Ken'); [print(l,'raw %.2f fit %.2f'%tuple(np.mean([np.corrcoef(track(i,s,l)[ok(R[i])],track(i,'ken',l)[ok(R[i])])[0,1] for i in (0,1)]) for s in ('raw','picown'))) for l in LOC]
