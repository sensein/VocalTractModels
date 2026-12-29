"""Which sounds differ most from the natural voice, in SPARC's reading (rms over the twelve channels, after removing each sentence's mean); two natural voices give the floor."""
import sys; sys.path.insert(0,'/root/prac'); from move import *; import collections
z=lambda X:X-X.mean(0); ks=list(TX); O=collections.defaultdict(lambda:collections.defaultdict(list)); B=collections.defaultdict(lambda:collections.defaultdict(list))
for k in ks:
    a=z(warp(*D[('am_michael',k)][:2])[0]); r=D[('am_michael',k)][2]
    for n in ('am_fenrir','r100','vl'):
        b=z(warp(*D[(n,k)][:2])[0]); e=(b-a).reshape(-1,8,12)
        for i in range(len(e)): O[r[i]][n].append(np.sqrt((e[i]**2).mean())); B[r[i]][n].append(e[i].mean(0))
print('sound  n  other voice  rule  voice lengths | our mean offset TDx TDy TTx TTy ULy LLy (rule)')
for p,v in sorted(O.items(),key=lambda q:-np.mean(q[1]['r100'])): m=np.mean(B[p]['r100'],0); print(p.ljust(4),len(v['r100']),'%.2f %.2f %.2f'%tuple(np.mean(v[n]) for n in ('am_fenrir','r100','vl')),m[[0,1,4,5,9,11]].round(1))
