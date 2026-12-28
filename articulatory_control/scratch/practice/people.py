"""Sound lengths of 16 people (TIMIT sample in NLTK, hand marks): how much follows from context, from one gain per utterance, and from both together. Every talker is left out of the learning."""
import glob,os,numpy as np,collections
VW=set('iy ih eh ey ae aa aw ay ah ao oy ow uh uw ux er ax ix axr ax-h'.split()); GRP=dict(stopU='p t k',stopD='b d g',flap='dx q',fricU='s sh f th hh',fricD='z zh v dh hv',nas='m n ng em en eng nx',gl='l r w y el',aff='ch jh'); G={p:g for g,s in GRP.items() for p in s.split()}; G.update({v:'V' for v in VW})
def load():
    U=[]
    for f in sorted(glob.glob('/root/timit/d/timit/*/*.phn')):
        P=[l.split() for l in open(f)]; P=[(int(a)/16000,int(b)/16000,p) for a,b,p in P]; W=[l.split() for l in open(f[:-3]+'wrd')]; W=[(int(a)/16000,int(b)/16000,w) for a,b,w in W]; o=[]
        for a,b,p in P:          # closure and release of a stop are one sound
            if p in ('h#','pau','epi'): o.append(['#',a,b]); continue
            if p.endswith('cl'): o.append([p[:-2],a,b,'cl']); continue
            if o and len(o[-1])==4 and (o[-1][0]==p or (p in('jh','ch') and o[-1][0] in 'dt')): o[-1]=[p,o[-1][1],b]; continue
            o.append([p,a,b])
        U.append((f.split('/')[-2],os.path.basename(f)[:-4],[x[:3] for x in o],W))
    return U
def rows(U):
    R=[]
    for u,(sp,ut,P,W) in enumerate(U):
        n=len(P)
        for k in range(1,n-1):
            p,a,b=P[k]
            if p=='#' : continue
            w=[x for x in W if x[0]-.002<=(a+b)/2<=x[1]+.002]; w=w[0] if w else (a,b,'?'); last=int(any(P[j][0]=='#' for j in range(k+1,min(n,k+4))) and not any(P[j][0] in VW for j in range(k+1,next((j for j in range(k+1,n) if P[j][0]=='#'),n)))); red=int(p in('ax','ix','axr','ax-h')); R.append(dict(u=u,sp=sp,ut=ut,p=p,pv=P[k-1][0],nx=P[k+1][0],on=int(a-w[0]<.004),of=int(w[1]-b<.004),last=last,w=w[2],nw=min(6,sum(w[0]-.002<=(x[1]+x[2])/2<=w[1]+.002 for x in P)),y=np.log(b-a),d=b-a,k=k))
    return R
def names(r,lev):
    g=G.get(r['p'],r['p']); o=['p='+r['p']]
    if lev>=1: gp,gn=G.get(r['pv'],r['pv']),G.get(r['nx'],r['nx']); o+=[f'pv={gp}|{g}',f'nx={gn}|{g}','pv='+r['pv'],'nx='+r['nx']]
    if lev>=2: o+=[f'on{r["on"]}{r["of"]}|{g}',f'last{r["last"]}|{g}',f'nw{r["nw"]}|{g}',f'last{r["last"]}|{r["p"]}']
    return o
def design(S,ix): X=np.zeros((len(S),len(ix))); [X.__setitem__((i,ix[a]),1.) for i,(r,lev) in enumerate(S) for a in names(r,lev) if a in ix]; return X
def predict(R,lev,l=3.):
    y=np.array([r['y'] for r in R]); sp=np.array([r['sp'] for r in R]); P=np.zeros(len(R))
    for s in sorted(set(sp)):
        tr=sp!=s; ix={}; [ix.setdefault(a,len(ix)) for r,t in zip(R,tr) if t for a in names(r,lev)]; X=design([(r,lev) for r in R],ix); m=y[tr].mean(); A=X[tr]; P[~tr]=X[~tr]@np.linalg.solve(A.T@A+l*np.eye(len(ix)),A.T@(y[tr]-m))+m
    return P,y
if __name__=='__main__':
    U=load(); R=rows(U); u=np.array([r['u'] for r in R]); sp=np.array([r['sp'] for r in R]); g=np.array([G.get(r['p'],r['p']) for r in R]); print('talkers',len(set(sp)),'utterances',len(U),'sounds',len(R)); ex=lambda P,y:'%.0f%%'%(100*(1-((y-P)**2).mean()/y.var()))
    for lev,nm in enumerate(('sound alone','+ neighbors','+ place in word, phrase end')):
        P,y=predict(R,lev); e=y-P; k=5.; up=np.array([e[(u==u[i])].sum()-e[i] for i in range(len(e))])/(k+np.array([(u==a).sum()-1 for a in u])); print(nm.ljust(30),'explained',ex(P,y),'with one gain per utterance',ex(P+up,y))
    # how each kind of sound follows the gain: gain measured on all the other kinds; learned on other talkers
    kinds=[k for k,c in collections.Counter(g).most_common(8)]; gain=np.zeros(len(e))
    for a in range(len(U)):
        for k in kinds: i=(u==a)&(g==k); j=(u==a)&(g!=k); gain[i]=e[j].mean() if j.sum() else 0
    print('share of the gain taken by each kind of sound:',{k:round(float((e[g==k]@gain[g==k])/(gain[g==k]@gain[g==k])),2) for k in kinds}); 
    ug=np.array([e[u==a].mean() for a in range(len(U))]); print('spread of the gain between utterances',ug.std().round(3),'expected by chance',(e.std()/np.sqrt(len(e)/len(U))).round(3),'fastest and slowest tenth',np.exp(np.percentile(ug,[10,90])).round(2))
    r2=y-(P+up); idx={(r['u'],r['k']):i for i,r in enumerate(R)}
    for lag in (1,2,3): q=[(r2[i],r2[idx[(a,k+lag)]]) for (a,k),i in idx.items() if (a,k+lag) in idx]; print('left over, sounds',lag,'apart: r = %.2f'%np.corrcoef(np.array(q).T)[0,1],len(q))
    # the same words by all talkers: does a sentence said slower keep its pattern?
    for s in ('sa1','sa2'):
        L=[(x[0],[z for z in x[2]]) for x in U if x[1]==s]; print(s,'seconds from first to last sound',np.round(sorted(p[-1][1]-p[0][2] for _,p in L),2).tolist())
