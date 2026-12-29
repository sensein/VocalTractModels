"""Constants of the voice, walls, noise, and the airway's hidden width, fitted to Ken's sound with the movements held fixed. No filter at the output. Learned on one sentence and tested on the other. Search: covariance matrix adaptation.
fit_voice.py sentence generations population workers out [start]"""
import sys; sys.path[:0]=['/root/ac/listen','/root/ac']; from voice_distance import *; import film.voice_fit
# name: (low, high, start, log scale)
PAR=dict(lc=(.4,.98,.65,0),ta=(.05,.8,.4,0),push=(.5,1.2,.8,0),zip=(.003,.05,.010,1),asp=(5e-10,6e-8,1e-8,1),fric=(1e-9,1e-7,1e-8,1),bite=(.4,4,1.5,1),bright=(1000,7000,3500,1),wall=(.1,1.2,.5,1),wall_m=(.8,3,1.5,1),wall_r=(400,4000,1600,1),wall_k=(2e4,5e5,1.5e5,1),loss=(.7,4,1.3,1),wide=(.5,4,1,1),nose_loss=(1,12,4,1),port=(.3,1.6,1,1),nose=(.6,1.6,1,1),rest=(-.02,.03,0,0),vary=(.5,2,1,0),puff=(0,.08,.03,0),larynx=(-.8,.8,0,0),throat=(-.7,.7,0,0),upper=(-.7,.7,0,0),mouth=(-.7,.7,0,0),lips=(-.7,.7,0,0),long=(.92,1.08,1,0))
NM=list(PAR); LO=np.array([np.log(p[0]) if p[3] else p[0] for p in PAR.values()]); HI=np.array([np.log(p[1]) if p[3] else p[1] for p in PAR.values()]); X0=(np.array([np.log(p[2]) if p[3] else p[2] for p in PAR.values()])-LO)/(HI-LO)
def values(x): v=LO+np.clip(x,0,1)*(HI-LO); return {n:float(np.exp(a) if PAR[n][3] else a) for n,a in zip(NM,v)}
W={'cochleagram, dB':(3.,2.),'level by band, vowel':(2.,1.),'level by band, s':(5.,.7),'level by band, nasal':(4.,.5),'level by band, stop':(5.,.5),'H1H2':(3.,1.),'A1P1':(3.,.7),'A1A3':(4.,.7),'A1A4':(5.,.7),'F1':(6.,1.),'F2':(6.,.7),'B1':(35.,.5),'A1P0':(2.,.4)}          # typical size, weight
def loss_of(D): return float(sum(w*D[k]/s for k,(s,w) in W.items())/sum(w for _,w in W.values()))
NCH[0]=28; NF[0]=9; MEM={}
def sound(x,i,rounds=2,seed=0,fit='picown'):
    v=values(x); 
    if (i,fit) not in MEM: MEM[(i,fit)]=pickle.load(open(f'/root/ac/{DATA}/fitsound_{fit}_{i}.pkl','rb')) if fit=='picown' else pickle.load(open(fit%i,'rb'))
    K=MEM[(i,fit)]; g=np.r_[np.full(3,v['larynx']),np.full(9,v['throat']),np.full(9,v['upper']),np.full(19,v['mouth']),np.full(2,v['lips'])]; g=ndimage.gaussian_filter1d(g,1.2,mode='nearest'); A=np.asarray(K['A'])*np.exp(g); L=np.asarray(K['L'])*v['long']; ga=FS.larynx(i); ga=ga+v['rest']
    par={k:v[k] for k in ('zip','asp','fric','bite','bright','wall','wall_m','wall_r','wall_k','loss','wide','nose_loss','vary','puff')}; FS.LC,FS.TA=v['lc'],v['ta']; c,p=FS.controls(Q_[i]['name']); y,o=FS.say(i,A,L,vel=Q_[i]['x'][:,8]*v['port'],nose=(td.NOSE_A*v['nose'],td.NOSE_L),par=par,seed=seed,rounds=rounds,ga=ga,ctl=(c,FS.slow(i,np.asarray(p))*v['push'])); return LAST[0][:len(y)],dict(c=o['c'],p=o['p'])
def cost(a):
    x,i=a
    try: y,_=sound(x,i); D=distance(y,i); L=loss_of(D)
    except Exception: return 9.
    return (L if np.isfinite(L) else 9.)+.03*float(((x-X0)**2).sum())+10*float((np.clip(-x,0,None)**2+np.clip(x-1,0,None)**2).sum())
class CMA:
    def __init__(s,x,sig,lam,seed=0): s.m=x.copy(); s.s=sig; s.n=n=len(x); s.l=lam; mu=lam//2; w=np.log(mu+.5)-np.log(np.arange(1,mu+1)); s.w=w/w.sum(); s.me=1/(s.w**2).sum(); s.cc=(4+s.me/n)/(n+4+2*s.me/n); s.cs=(s.me+2)/(n+s.me+5); s.c1=2/((n+1.3)**2+s.me); s.cm=min(1-s.c1,2*(s.me-2+1/s.me)/((n+2)**2+s.me)); s.d=1+2*max(0,np.sqrt((s.me-1)/(n+1))-1)+s.cs; s.pc=np.zeros(n); s.ps=np.zeros(n); s.C=np.eye(n); s.chi=np.sqrt(n)*(1-1/4/n+1/21/n**2); s.r=np.random.default_rng(seed); s.g=0
    def ask(s): d,B=np.linalg.eigh(s.C); s.D=np.sqrt(np.maximum(d,1e-12)); s.B=B; s.Y=(s.r.normal(size=(s.l,s.n))*s.D)@B.T; return s.m+s.s*s.Y
    def tell(s,f): k=np.argsort(f)[:len(s.w)]; y=s.w@s.Y[k]; s.m=s.m+s.s*y; s.g+=1; s.ps=(1-s.cs)*s.ps+np.sqrt(s.cs*(2-s.cs)*s.me)*(s.B@((s.B.T@y)/s.D)); h=np.linalg.norm(s.ps)/np.sqrt(1-(1-s.cs)**(2*s.g))<(1.4+2/(s.n+1))*s.chi; s.pc=(1-s.cc)*s.pc+h*np.sqrt(s.cc*(2-s.cc)*s.me)*y; s.C=(1-s.c1-s.cm)*s.C+s.c1*np.outer(s.pc,s.pc)+s.cm*(s.Y[k].T*s.w)@s.Y[k]; s.s*=np.exp((s.cs/s.d)*(np.linalg.norm(s.ps)/s.chi-1))
if __name__=='__main__':
    from multiprocessing import get_context
    si,G,P,WK,out=int(ARGS[0]),int(ARGS[1]),int(ARGS[2]),int(ARGS[3]),ARGS[4]; x0=pickle.load(open(ARGS[5],'rb'))['x'] if len(ARGS)>5 else X0; S=(0,1) if si==2 else (si,); E=CMA(x0,.12,P); best=(9.,x0); t=time.time()
    with get_context('spawn').Pool(WK) as pool:
        for g in range(G):
            X=E.ask(); f=np.array(pool.map(cost,[(x,i) for x in X for i in S],chunksize=1)).reshape(P,-1).mean(1); E.tell(f); k=int(np.argmin(f)); best=min(best,(float(f[k]),X[k]),key=lambda q:q[0]); pickle.dump(dict(x=E.m,best=best,s=E.s,g=g,v=values(E.m)),open(out,'wb'))
            if g%4==0: print(g,round(time.time()-t),'s best',round(best[0],3),'mean',round(float(f.mean()),3),'step',round(E.s,3),flush=True)
