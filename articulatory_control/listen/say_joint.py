"""New sentences with lengths and movements from the learned joint pattern, one gain, and hearing: plan, speak, listen, correct the aim. Env OUTF, KS, GAIN, WGT (0: lengths only), ROUNDS, PITCH=voice."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']
from control.joint import *; import json,subprocess; OUTFILE_=os.environ['OUTF']; WGT=float(os.environ.get('WGT','1.0')); GAIN_=float(os.environ.get('GAIN','1.2')); ROUNDS_=int(os.environ.get('ROUNDS','3'))
def segments(words,d):
    """The learned lengths on our sounds; closure and release share a stop's length as in the film's rule."""
    seg,acc=timing(words,rate=1.); g=[]; [g[-1].append(s) if s[0].endswith('+') else g.append([s]) for s in seg]; t0=.15; s2=[]; new=[]
    for x,y in zip(g,d):
        z=x[-1][2]-x[0][1]; st=t0
        for p,a,b in x: e=t0+(b-a)*y/z; s2.append((p,t0,e)); t0=e
        new.append((st,t0))
    return s2,[next(((q0,q1) for (q0,q1),x in zip(new,g) if abs(x[0][1]-a)<1e-6),(a,b)) for a,b in acc],np.array([n[0] for n in new]+[new[-1][1]])
def job(a):
    q,prev=a; T_,_=learn(); g=speaker(); seg,acc,ed=q['seg'],q['acc'],q['ed']; T=int(np.ceil((seg[-1][2]+.25)/DT/50)*50); t=np.arange(ed[0],ed[-1]-.01,.02); M=q['mv'].shape[1]; tc=np.concatenate([x+(np.arange(M)+.5)/M*(y-x) for x,y in zip(ed[:-1],ed[1:])]); goal=np.stack([np.interp(t+.01,tc,c) for c in q['mv'].reshape(-1,12).T],1); aim=goal if prev is None else prev['aim']
    off(); H_=pickle.load(open('/root/prac/hearnet.pkl','rb')); P_=parts(seg); cc=np.array([.5*(x+y_) for _,x,y_ in P_]); oo=np.argsort(cc); lh_=ndimage.gaussian_filter1d(np.interp(np.arange(T)*DT,cc[oo],np.array([T_[p]['lh'] for p,_,_ in P_])[oo]),8); fx=(lh_,velum(seg,T),folds(seg,T),breath(seg,acc,T)); gg=follow_heard(H_,aim,t[0],*fx,weight=WGT)
    K=practice(seg,T,T_,commands0(T_),g,start=None if prev is None else jax.tree.map(f4,prev['q']),n=300 if prev is None else 130); f0=q.get('f0'); f0=pitch(seg,acc,T) if f0 is None else np.interp(np.arange(T)*DT,q['f0t'],f0); y,o=voice_it(K,seg,acc,T,f0,g,rounds=3); i=np.round((t[0]+(np.arange(len(goal))+.5)*.02)/DT).astype(int)
    return q['k'],dict(y=finish(y),seg=seg,acc=acc,K={a:b for a,b in K.items() if a!='q'},q=jax.tree.map(np.array,K['q']),goal=goal,aim=aim,t0=t[0],mapped=np.array(gg(f4(K['z']),f4(K['j']),f4(K['lips']))))
def rounds(p,Q,out,n_=ROUNDS_):
    R=None; c0=lambda x:x-x.mean(0)
    for n in range(n_):
        R=dict(p.map(job,[(q,None if R is None else R[q['k']]) for q in Q],chunksize=1)); pickle.dump(R,open(out,'wb')); tg=out[:-4]; pickle.dump([(k,(r['y']/abs(r['y']).max()*.5).astype('float32'),16000) for k,r in R.items()],open(tg+'.in','wb')); subprocess.run(['/root/sp/.venv/bin/python','/root/sp/enc_only.py',tg+'.in',tg+'.out','4'],check=True,capture_output=True,cwd='/root/sp'); H=dict(pickle.load(open(tg+'.out','rb'))); s=[]
        for k,r in R.items():
            h=H[k]['ema']; ti=r['t0']+(np.arange(len(r['goal']))+.5)*.02; h=np.stack([np.interp(ti,(np.arange(len(h))+.5)*.02,c) for c in h.T],1); e=c0(r['goal'])-c0(h); r['aim']=c0(r['mapped'])+.7*np.clip(e,-1.,1.); s.append(np.mean([np.corrcoef(h[:,j],r['goal'][:,j])[0,1] for j in range(12)]))
        print('try',n,'heard against the goal %.2f'%np.mean(s),np.round(s,2).tolist(),flush=True); [os.remove(tg+x) for x in ('.in','.out')]
    return R
if __name__=='__main__':
    from multiprocessing import get_context
    import gennet2 as gennet,draw_v,torch; TX=json.load(open('/root/prac/sentences.json')); N=[]
    for s in torch.load('/root/prac/gennet2.pt'): n=gennet.Net(5*len(gennet.PH)+24); n.load_state_dict(s); n.eval(); N.append(n)
    Q=[]
    for k in os.environ.get('KS','d2,d7,E,H').split(','): w=draw_v.words(TX[k]); d,m=gennet.make(N,w,gain=GAIN_); seg,acc,ed=segments(w,d); Q.append(dict(k=k,seg=seg,acc=acc,ed=ed,mv=m[:,:,:12],**({} if os.environ.get('PITCH')=='rule' else dict(f0t=np.concatenate([a+(np.arange(gennet.M)+.5)/gennet.M*(b-a) for a,b in zip(ed[:-1],ed[1:])]),f0=106*2**(ndimage.gaussian_filter1d(m[:,:,12].reshape(-1)*3,3)/12))))); print(k,' '.join(f'{p}:{1000*(b-a):.0f}' for p,a,b in seg))
    with get_context('spawn').Pool(4) as p: rounds(p,Q,OUTFILE_)
