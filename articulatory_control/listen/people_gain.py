"""One gain or several? The two sentences that all 16 talkers read: how each kind of sound and each word follows the talker's overall pace."""
import sys; sys.path.insert(0,'/root/prac'); from people import *
U=load(); R=rows(U); O=collections.defaultdict(list); WS=[]
for s in ('sa1','sa2'):
    T={}; C={}; WD={}
    for u,(sp,ut,P,W) in enumerate(U):
        if ut!=s: continue
        r=[x for x in R if x['u']==u]; T[sp]=np.log(sum(x['d'] for x in r)); [C.setdefault(G.get(x['p'],x['p']),{}).setdefault(sp,[]).append(x['d']) for x in r]; [WD.setdefault((i,w),{}).__setitem__(sp,np.log(b-a)) for i,(a,b,w) in enumerate(W)]
    t=np.array([T[k] for k in sorted(T)]); t0=t-t.mean()
    for c,v in C.items():
        if len(v)==16: y=np.array([np.log(sum(v[k])) for k in sorted(T)]); O[c].append(((y-y.mean())@t0/(t0@t0),np.mean([sum(v[k]) for k in v])))
    M=np.array([[v.get(k,np.nan) for k in sorted(T)] for v in WD.values()]); D=M-np.nanmean(M,1,keepdims=True); print(s,'pace differs between talkers by',(100*t.std()).round(),'percent; word lengths: one shared pattern explains %.0f percent, with one gain %.0f percent of all variation'%(100*(1-np.nanvar(D)/np.nanvar(M)),100*(1-np.nanvar(D-t0)/np.nanvar(M))),'; of the differences between talkers, one gain explains %.0f percent'%(100*(1-np.nanvar(D-t0)/np.nanvar(D)))); 
    A=np.where(np.isnan(D-t0),0,D-t0); c=np.corrcoef(A); print('  neighboring words, left over r = %.2f'%np.mean([c[i,i+1] for i in range(len(c)-1)])); WS+=[(w,(np.nansum(d*t0)/np.sum(t0**2)).round(2)) for (_,w),d in zip(WD,D)]
print('share of the pace change taken, 1 = in proportion:',{c:(np.mean([a for a,_ in v]).round(2),'%d ms'%(1000*np.mean([b for _,b in v]))) for c,v in O.items()}); print(WS)
