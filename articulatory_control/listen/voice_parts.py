"""The film's two sentences with one part of the synthesizer changed at a time, the movements held fixed (the fit to the picture). Keeps the sound before any output filter."""
import sys; sys.path.insert(0,'/root/ac'); ARGS=sys.argv[1:]; sys.argv=['x','none']; import pickle,time,numpy as np; import film.say as FS; from film.say import td,DATA,Q_,SEG
LAST=[None]; _b=FS.band
def _keep(s): LAST[0]=np.array(s); return _b(s)
FS.band=_keep
def make(si,K,lc=None,ta=None,push=1.,port=1.,par=None,seed=0,rounds=4,nose=None):
    """One sentence. K: a fit with areas A, L (glottis to lips). push scales the lung pressure, port the opening of the velum."""
    FS.LC=lc or LC0; FS.TA=ta or TA0; ps=FS.push if False else None; c,p=FS.controls(Q_[si]['name']); y,o=FS.say(si,K['A'],K['L'],vel=Q_[si]['x'][:,8]*port,nose=nose,par=par,seed=seed,rounds=rounds,ctl=None if push==1. else (c,FS.slow(si,np.asarray(p))[:]*push)) ; return dict(y=y,raw=LAST[0][:len(y)],c=o['c'],p=o['p'],ag=o['o'][::td.UP,5],U=o['o'][::td.UP,3])
LC0,TA0=FS.LC,FS.TA
NEW=dict(lc=.65,ta=.4,push=.7,par=dict(asp=1.5e-8,vary=1.,puff=.03))
CASES={'as before':{}, 'nose shut':dict(port=0.),'nose half':dict(port=.5),'wall sound .3':dict(par=dict(wall=.3)),'new voice':NEW,'new voice, nose shut':dict(NEW,port=0.),'new voice, wall sound .3':dict(NEW,par=dict(NEW['par'],wall=.3)),'new voice, walls stiffer':dict(NEW,par=dict(NEW['par'],wall_m=2.,wall_r=800.,wall_k=8e4)),'new voice, softer pulses':dict(NEW,par=dict(NEW['par'],zip=.02))}
def one(a):
    n,i=a; K=pickle.load(open(f'/root/ac/{DATA}/fitsound_picown_{i}.pkl','rb')); t=time.time(); r=make(i,K,**CASES[n]); r['s']=time.time()-t; return (n,i),r
if __name__=='__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(4) as p: R=dict(p.imap_unordered(one,[(n,i) for n in CASES for i in (0,1)]))
    print({k:round(r['s']) for k,r in list(R.items())[:4]}); pickle.dump(R,open('/root/prac/parts.pkl','wb'))
