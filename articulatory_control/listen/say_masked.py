"""New sentences said by the model of the mouth, with lengths, movements, and pitch from the masked network (masked/say.py) as the goal, and the new voice settings (listen/texture_versions.py). After each try the model listens to itself through SPARC, learns anew what to expect to hear, and corrects its aim.
Env: OUTF, SRC (masked/say.py's file), KIND, KS, WGT, ROUNDS, SLOW (stretches lengths and movements), RELEARN=0/1."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']; E_=os.environ.get
from control.joint import *; import json,subprocess,time,control.speak as CS; WGT=float(E_('WGT','1.5')); SLOW=float(E_('SLOW','1')); LC0,TA0=CS.LC,CS.TA; c0=lambda x:x-x.mean(0)
def voice(new=True):
    CS.TDPAR.clear(); CS.LC,CS.TA=LC0,TA0
    if new: CS.LC,CS.TA=.65,.4; CS.TDPAR.update(asp=1.5e-8,vary=1.,puff=.03)
    return .7 if new else 1.
def segments(words,d):
    """The learned lengths on our sounds; closure and release share a stop's length as in the film's rule."""
    seg,acc=timing(words,rate=1.); g=[]; [g[-1].append(s) if s[0].endswith('+') else g.append([s]) for s in seg]; t0=.15; s2=[]; new=[]
    for x,y in zip(g,d):
        z=x[-1][2]-x[0][1]; st=t0
        for p,a,b in x: e=t0+(b-a)*y/z; s2.append((p,t0,e)); t0=e
        new.append((st,t0))
    return s2,[next(((q0,q1) for (q0,q1),x in zip(new,g) if abs(x[0][1]-a)<1e-6),(a,b)) for a,b in acc],np.array([n[0] for n in new]+[new[-1][1]])
def job(a):
    q,prev,H_=a; T_,_=learn(); g=speaker(); seg,acc,ed=q['seg'],q['acc'],q['ed']; T=int(np.ceil((seg[-1][2]+.25)/DT/50)*50); t=np.arange(ed[0],ed[-1]-.01,.02); goal=np.stack([np.interp(t+.01,q['mt'],c) for c in q['mv'].T],1); aim=goal if prev is None else prev['aim']; off(); qs=voice()
    P_=parts(seg); cc=np.array([.5*(x+y_) for _,x,y_ in P_]); oo=np.argsort(cc); lh_=ndimage.gaussian_filter1d(np.interp(np.arange(T)*DT,cc[oo],np.array([T_[p]['lh'] for p,_,_ in P_])[oo]),8); ps=breath(seg,acc,T); fx=(lh_,velum(seg,T),folds(seg,T),ps); gg=follow_heard(H_,aim,t[0],*fx,weight=WGT)
    K=practice(seg,T,T_,commands0(T_),g,start=None if prev is None else jax.tree.map(f4,prev['q']),n=300 if prev is None else 130); f0=np.interp(np.arange(T)*DT,q['mt'],q['f0']); y,o=voice_it(K,seg,acc,T,f0,g,rounds=3,ps=qs*ps)
    return q['k'],dict(raw=y,y=finish(y),seg=seg,acc=acc,K={a:b for a,b in K.items() if a!='q'},q=jax.tree.map(np.array,K['q']),goal=goal,aim=aim,t0=t[0],f0=f0,mapped=np.array(gg(f4(K['z']),f4(K['j']),f4(K['lips']))))
def listen(R,tg):
    pickle.dump([(k,(r['y']/abs(r['y']).max()*.5).astype('float32'),16000) for k,r in R.items()],open(tg+'.in','wb')); subprocess.run(['/root/sp/.venv/bin/python','/root/sp/enc_only.py',tg+'.in',tg+'.out','4'],check=True,capture_output=True,cwd='/root/sp'); H=dict(pickle.load(open(tg+'.out','rb'))); [os.remove(tg+x) for x in ('.in','.out')]; return H
def rounds(p,Q,out,H_,n_,relearn=True):
    import listen.hear_itself as HI; R=None; tg=out[:-4]; new=[]
    for n in range(n_):
        t=time.time(); R=dict(p.map(job,[(q,None if R is None else R[q['k']],H_) for q in Q],chunksize=1)); C=listen(R,tg); s=[];z=[];x=[]
        for k,r in R.items():
            ti=r['t0']+(np.arange(len(r['goal']))+.5)*.02; h=np.stack([np.interp(ti,(np.arange(len(C[k]['ema']))+.5)*.02,c) for c in C[k]['ema'].T],1); r['heard']=h; cr=lambda a,b:np.mean([np.corrcoef(a[:,j],b[:,j])[0,1] for j in range(12)]); s.append(cr(h,r['goal'])); x.append(cr(r['mapped'],r['goal'])); z.append(h.std(0).mean()/r['goal'].std(0).mean())
        print('try',n,'heard against the goal %.2f size %.2f; expected %.2f; %d s'%(np.mean(s),np.mean(z),np.mean(x),time.time()-t),np.round(s,2).tolist(),flush=True); pickle.dump(R,open(out,'wb')); pickle.dump(R,open(f'{tg}_{n}.pkl','wb'))
        if n==n_-1: break
        if relearn:
            t=time.time(); new+=[(k,HI.rs(HI.fromK(r),len(C[k]['ema'])),C[k]['ema'],C[k]['loudness']) for k,r in R.items()]; H_=HI.fit(HI.pairs()+new*2,seeds=2,ep=40); print('learned anew',round(time.time()-t),'s',flush=True)
            for k,r in R.items(): ti=r['t0']+(np.arange(len(r['goal']))+.5)*.02; X=HI.rs(HI.fromK(r),len(C[k]['ema'])); m=np.array(HI.run(H_,f4(X))); r['mapped']=np.stack([np.interp(ti,(np.arange(len(m))+.5)*.02,c) for c in m.T],1)
        for k,r in R.items(): e=c0(r['mapped'])-c0(r['heard']); r['aim']=c0(r['goal'])+.7*np.clip(e,-1.,1.)          # aim: the goal, moved by what was expected and not heard
    return R
if __name__=='__main__':
    from multiprocessing import get_context
    import draw_v; TX=json.load(open('/root/prac/sentences.json')); M=pickle.load(open(E_('SRC','/root/prac/ms.pkl'),'rb')); Q=[]
    for k in E_('KS','d2,d7,E,H').split(','): c=M[(E_('KIND','square'),0,k)]; seg,acc,ed=segments(draw_v.words(TX[k]),np.diff(c['ed'])*SLOW); m=c['m']; mt=(np.arange(len(m))*.01+.005-c['ed'][0])*SLOW+.15; Q.append(dict(k=k,seg=seg,acc=acc,ed=ed,mv=m[:,:12],mt=mt,f0=106*2**(m[:,12]*3/12)))
    H_=pickle.load(open(E_('HEAR','/root/prac/hearnet.pkl'),'rb'))
    with get_context('spawn').Pool(4) as p: rounds(p,Q,os.environ['OUTF'],H_,int(E_('ROUNDS','3')),E_('RELEARN','1')=='1')
