import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
from control.speak import *; import film.tongue_fit_sound as TF_; import film.say as SAY; from vt import timedomain as td
import pickle, json
LAST={}; _s=td.synth
def rec(A,L,ps,ct,ga,vel,an=None,ta=.2,lc=.6,**k): LAST.clear(); LAST.update(A=np.array(A),L=np.array(L),ps=np.array(ps),ct=np.array(ct),ga=np.array(ga),vel=np.array(vel),par=k.get('par'),seed=k.get('seed',0),grow=k.get('grow'),nose=k.get('nose')); return _s(A,L,ps,ct,ga,vel,an,ta,lc,**k)
td.synth=rec
def job(a):
    kind,n=a
    if kind=='film':
        nm,i=n; K=pickle.load(open(f'{DATA}/fitsound_{nm}_{i}.pkl','rb')); A,L,(y,o)=say_fit(K,i); T=len(LAST['A']); from film.voice_fit import f0s as F; q=Q_[i]; return kind,n,dict(LAST,y=band(y),o=o[...,:] if False else None,f0=np.asarray(F(q,T)) if F else None,seg=[(p,x-q['t0'],z-q['t0']) for p,x,z in SEG[i]],post='band')
    T_,_=learn(); g=speaker()
    if kind=='prac':
        from swap import load; r=load()[n]; seg,acc=r['seg'],r['acc']; T=len(r['K']['A']); y,o=voice_it(r['K'],seg,acc,T,pitch(seg,acc,T),g); return kind,n,dict(LAST,y=finish(y),f0=pitch(seg,acc,T),seg=seg,post='finish',L=r['K']['L'])
    s=json.load(open('results/film_events.json'))[n]['item']; ph=[c for c in s if c!="'"]; st=[c for c in s].index("'") if "'" in s else None; v=[j for j,x in enumerate(ph) if x in VOW]; seg,acc=timing([(ph,v[-1],1)]); U0=commands0(T_); T=int((seg[-1][2]+.25)/DT); y,K,o=say_new(seg,acc,T,T_,U0,g,trials=2,log=lambda *a:None); return kind,n,dict(LAST,y=finish(y),f0=pitch(seg,acc,T),seg=seg,post='finish',item=s,lab=ph)
if __name__=='__main__':
    from multiprocessing import get_context
    J=[('prac',k) for k in ['d%d'%i for i in range(1,9)]+list('ABCDEFGH')]+[('film',(m,i)) for m in ('v3','picown') for i in (0,1)]+[('item',n) for n in range(31)]
    with get_context('spawn').Pool(4) as p: R=[]; [ (R.append(r),pickle.dump(R,open('/root/prac/inputs.pkl','wb')) if len(R)%8==0 else 0,print(r[0],r[1],flush=True)) for r in p.imap_unordered(job,J,chunksize=1)]
    pickle.dump(R,open('/root/prac/inputs.pkl','wb')); print('all',len(R))
