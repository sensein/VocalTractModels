"""The film's two sentences, all of SPARC's time channels: its reading of Ken's sound against its reading of our model's sound. Pitch, intensity, movement, and their timing at closures and releases. Copied from the film's sound in our model: the pitch, where the voice is on, the borders of the sounds, and the lung pressure from vowel to vowel."""
import sys; sys.path.insert(0,'/root/ac/listen'); from film_stages import *
CH=dict(p=(9,11),b=(9,11),v=(9,11),t=(5,),d=(5,),n=(5,),s=(5,),z=(5,),l=(5,),k=(1,),g=(1,)); CH['ʃ']=(5,)
db=lambda x:20*np.log10(np.maximum(x/np.percentile(x,95),3e-3))
def cross(y,t,a,b,up):
    """Time between a and b where y passes half way between its extremes there, rising or falling."""
    m=(t>=a)&(t<=b); z=y[m]; q=t[m]; h=.5*(z.max()+z.min()); 
    if z.max()-z.min()<4: return np.nan          # less than 4 dB: no clear change
    s=(z[1:]-h)*(1 if up else -1)>=0; s0=(z[:-1]-h)*(1 if up else -1)<0; i=np.flatnonzero(s&s0); 
    if not len(i): return np.nan
    i=i[np.argmin(abs(q[i]-(a+b)/2))]; return q[i]+(h-z[i])/(z[i+1]-z[i])*.01
for mod in ('picown','v3'):
    E={k:[] for k in ('fall into closure','rise at release','voice off','voice on','movement extreme')}; X=[]
    for i,r in enumerate(S):
        k,o=r['fe']['film'],r['fe'][mod]; t=r['t']; v=(k['per']>.6)&(o['per']>.6)&(k['loud']>.15*np.percentile(k['loud'],95)); st=lambda f:12*np.log2(f/np.median(f[v])); a,b=st(k['pitch']),st(o['pitch']); e=b-a; L1,L2=db(k['loud']),db(o['loud']); w=t<r['seg'][-1][2]
        for pre in ('',): 
            X.append(dict(pr=np.corrcoef(a[v],b[v])[0,1],perr=np.median(abs(e[v])),range_ken=np.subtract(*np.percentile(a[v],[95,5])),range_ours=np.subtract(*np.percentile(b[v],[95,5])),voiced_agree=np.mean((k['per'][w]>.5)==(o['per'][w]>.5)),lr=np.corrcoef(L1[w],L2[w])[0,1],lerr=np.median(abs(L1-L2)[w]),lsd_ken=L1[w].std(),lsd_ours=L2[w].std(),rise_ken=np.percentile(L1[2:]-L1[:-2],98),rise_ours=np.percentile(L2[2:]-L2[:-2],98),floor_ken=np.percentile(L1[w],10),floor_ours=np.percentile(L2[w],10)))
        sg=r['seg']
        for n,(p,s,z) in enumerate(sg):
            c=p.rstrip('+')
            if p.endswith('+') or c not in CH: continue
            z2=sg[n+1][2] if n+1<len(sg) and sg[n+1][0]==p+'+' else z
            if s-.06<t[0] or z2+.06>t[-1]: continue
            d=lambda y1,y2,a_,b_,up:1000*(cross(y2,t,a_,b_,up)-cross(y1,t,a_,b_,up)); E['fall into closure'].append((c,d(L1,L2,s-.05,s+.05,False))); E['rise at release'].append((c,d(L1,L2,z-.05,z+.05,True))); q1,q2=40*k['per'],40*o['per']
            if c in 'ptksʃ': E['voice off'].append((c,d(q1,q2,s-.06,s+.06,False))); E['voice on'].append((c,d(q1,q2,z2-.06,z2+.07,True)))
            m=(t>s-.03)&(t<z+.03); f=lambda e:(e[:,9]-e[:,11]) if c in 'pbv' else -e[:,CH[c][0]]; g1,g2=f(r['ref']),f(r['heard '+mod]); E['movement extreme'].append((c,1000*(t[m][np.argmin(g2[m])]-t[m][np.argmin(g1[m])]),g1[m].min(),g2[m].min()))
    print('\n==',mod); [print(k.ljust(14),' '.join('%.2f'%x[k] for x in X)) for k in X[0]]
    for k,v in E.items():
        a=np.array([x[1] for x in v],float); g=~np.isnan(a); print(k.ljust(20),'ours later by %.0f ms (median), half within %.0f to %.0f, clear in %d of %d'%(np.median(a[g]),*np.percentile(a[g],[25,75]),g.sum(),len(a)),[(x[0],round(x[1])) for x in v if x[1]==x[1] and abs(x[1])>25])
    m=np.array([x[2:] for x in E['movement extreme']]); sd=1.2; print('closure depth: ours less closed by %.2f (channel units, spread of the channel about 1.2)'%np.mean(m[:,1]-m[:,0]))
