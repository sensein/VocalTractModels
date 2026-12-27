import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']; exec(open('/root/prac/fitw.py').read().split("if __name__")[0]); import control.speak as CS2
def rul(ix,rate): return [ (lambda q,w:(*ttsdur.matched(q,w),lens(timing(w,rate=rate)[0])))(KK[i],words_(KK[i])) for i in ix]
TE=list(range(120,220)); print('tune sentences',TUNE)
for r in (1.25,.9,.8): print('rule table',r,'tune',score([(a,b,c,0) for a,b,c in rul(TUNE,r)]),'held out',score([(a,b,c,0) for a,b,c in rul(TE,r)]))
# table refitted: one mean per sound, from sentences 0 to 119
M={}
for i in range(120):
    a,b=ttsdur.matched(KK[i],words_(KK[i])); [M.setdefault(p,[]).append(np.log(x)) for p,x in zip(a,b) if x==x]
M={p:np.mean(v) for p,v in M.items()}; R=[]
for i in TE: a,b=ttsdur.matched(KK[i],words_(KK[i])); R.append((a,b,np.exp([M.get(p,-2.4) for p in a]),0))
print('one length per sound, refitted (',len(M),'numbers), held out',score(R))
# rule table with refitted lengths (its context rules kept)
D={p:[] for p in INH}
for i in range(120):
    w=words_(KK[i]); a,b=ttsdur.matched(KK[i],w); c=lens(timing(w,rate=1.)[0]); [D[p].append(np.log(x/y)) for p,x,y in zip(a,b,c) if x==x and p in D]
for p,v in D.items():
    if v: k=np.exp(np.mean(v)); CS2.INH[p]=(INH[p][0]*k,INH[p][1]*k)
print('rule table refitted (',len(D),'numbers and its rules), held out',score([(a,b,c,0) for a,b,c in rul(TE,1.)]))
