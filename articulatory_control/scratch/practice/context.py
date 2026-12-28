"""How much of the natural voice's sound lengths follows from the sound, its neighbors, its place, and one gain per sentence. Learned on 120 sentences, tested on 100."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); import pickle,numpy as np,ttsdur
KK=pickle.load(open('/root/tts/kk.pkl','rb'))[:220]; V=set('i ɪ ɛ æ ɑ ʌ ʊ u aɪ oʊ ə ɚ eɪ'.split())
def cl(p): return 'V' if p in V else 'stopU' if p in 'ptk' else 'stopD' if p in 'bdg' else 'fricU' if p in 'sʃfh' else 'fricD' if p in 'zvð' else 'nas' if p in 'nmŋ' else 'gl' if p in 'lwjɹ' else p
R=[]
for i,q in enumerate(KK):
    w=[(p,next((j for j,x in enumerate(p) if x in V and x!='ə'),None),c) for _,p,c in q['words']]; r,d=ttsdur.matched(q,w); F=[]
    for wi,(ph,st,c) in enumerate(w):
        nv=[k for k,p in enumerate(ph) if p in V]
        for k,p in enumerate(ph): F.append((p,int(bool(c)),int(k==st and c),int(k==0),int(k==len(ph)-1),int(wi==len(w)-1),int(bool(nv) and k>nv[-1]),len(ph)))
    n=len(r); [R.append(dict(s=i,v=q['voice'],p=F[k][0],pv=F[k-1][0],nx=F[k+1][0],f=F[k][1:],y=np.log(d[k]),pos=k)) for k in range(1,n-1) if d[k]==d[k]]
tr=[r for r in R if r['s']<120]; te=[r for r in R if r['s']>=120]
def names(r,lev):
    p=r['p']; o=['p='+p,'v='+r['v']]
    if lev>=1: o+=[f'pv={cl(r["pv"])}|{cl(p)}',f'nx={cl(r["nx"])}|{cl(p)}','pv='+r['pv'],'nx='+r['nx']]
    if lev>=2: c,st,on,of,last,coda,ln=r['f']; o+=[f'c{c}|{cl(p)}',f'st{st}|{cl(p)}',f'on{on}|{cl(p)}',f'of{of}|{cl(p)}',f'last{last}|{cl(p)}',f'coda{coda}|{cl(p)}',f'ln{min(ln,6)}']
    if lev>=3: o+=[f'j={cl(r["pv"])}|{p}|{cl(r["nx"])}',f'k={p}|{r["f"][1]}{r["f"][2]}{r["f"][3]}{r["f"][4]}',f'pp={r["pv"]}>{p}',f'nn={p}>{r["nx"]}']
    return o
def fit(lev,l=3.):
    ix={}; [ix.setdefault(a,len(ix)) for r in tr for a in names(r,lev)]; M=lambda S:np.array([[0]]) if not S else sum((lambda X:[X.__setitem__((i,ix[a]),1.) for i,r in enumerate(S) for a in names(r,lev) if a in ix] and [X])(np.zeros((len(S),len(ix)))),np.zeros((len(S),len(ix))))
    A=M(tr); y=np.array([r['y'] for r in tr]); m=y.mean(); b=np.linalg.solve(A.T@A+l*np.eye(A.shape[1]),A.T@(y-m)); return M(te)@b+m,A@b+m,len(ix)
Y=np.array([r['y'] for r in te]); S=np.array([r['s'] for r in te]); q=.025/np.sqrt(12); print('sounds',len(tr),len(te),'spread of log length',Y.std().round(3),'from the 25 ms steps alone about',np.sqrt(np.mean((q/np.exp(Y))**2)).round(3))
s=lambda P:('r %.3f  rms %.3f  explained %.0f%%'%(np.corrcoef(P,Y)[0,1],np.sqrt(((P-Y)**2).mean()),100*(1-((P-Y)**2).mean()/Y.var())))
def gain(P,k=6.): e=Y-P; o=np.zeros(len(Y)); [o.__setitem__(i,e[(S==S[i])&(np.arange(len(Y))!=i)].sum()/(k+(S==S[i]).sum()-1)) for i in range(len(Y))]; return P+o
for lev,nm in enumerate(('sound alone','+ neighbors','+ stress, place in word, last word','+ joint combinations')):
    P,_,n=fit(lev,[1,3,3,6][lev]); print(nm.ljust(36),s(P),'| with one gain per sentence',s(gain(P)),n)
e=Y-P; adj=[(e[i],e[i+1]) for i in range(len(te)-1) if te[i]['s']==te[i+1]['s'] and te[i+1]['pos']==te[i]['pos']+1]; two=[(e[i],e[i+2]) for i in range(len(te)-2) if te[i]['s']==te[i+2]['s'] and te[i+2]['pos']==te[i]['pos']+2]; print('what is left: neighbor correlation',np.corrcoef(np.array(adj).T)[0,1].round(2),'two apart',np.corrcoef(np.array(two).T)[0,1].round(2),'spread of sentence gain',np.std([e[S==k].mean() for k in set(S)]).round(3),'expected by chance',(e.std()/np.sqrt(len(e)/100)).round(3))
