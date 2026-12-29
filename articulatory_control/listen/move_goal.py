"""One natural voice's own movements as the goal, at that voice's lengths: how natural can the model get? Env OUTF, KS, WT_, VOICE."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']
from control.joint import *; import json; OUTFILE_=os.environ['OUTF']; WGT=float(os.environ.get('WGT','1.5')); VO=os.environ.get('VOICE','am_michael')
def job(a):
    k,prev=a
    import move; T_,_=learn(); e,ed,_=move.D[(VO,k)]; r=pickle.load(open('/root/prac/voicesrc.pkl','rb'))[k]; seg=r['seg']; eo=move.edges_model(seg); T=int(np.ceil((seg[-1][2]+.25)/DT/50)*50)
    t=np.arange(eo[0]-.06,eo[-1]+.06,.02); src=np.interp(t+.01,np.r_[eo[0]-.1,eo[:-1],eo[-1],eo[-1]+.1],np.r_[ed[0]-.1,ed[:-1],ed[-2]+(ed[-2]-ed[-3])*0+min(ed[-1]-ed[-2],eo[-1]-eo[-2]),ed[-2]+min(ed[-1]-ed[-2],eo[-1]-eo[-2])+.1]); goal=np.stack([np.interp(src,(np.arange(len(e))+.5)*.02,c) for c in e.T],1)
    g=speaker(); aim=goal if prev is None else prev['aim']; follow(aim,t[0],1.,WGT) if WGT else None
    K=practice(seg,T,T_,commands0(T_),g,start=None if prev is None else jax.tree.map(f4,prev['q']),n=300 if prev is None else 130); y,o=voice_it(K,seg,r['acc'],T,pitch(seg,r['acc'],T),g,rounds=3); i=np.round((t[0]+(np.arange(len(goal))+.5)*.02)/DT).astype(int)
    return k,dict(y=finish(y),seg=seg,acc=r['acc'],K={a:b for a,b in K.items() if a!='q'},q=jax.tree.map(np.array,K['q']),goal=goal,aim=aim,t0=t[0],mapped=np.array(jax.vmap(channels)(f4(K['z'][i]),f4(K['j'][i]),f4(K['lips'][i]))))
if __name__=='__main__':
    from multiprocessing import get_context
    X=pickle.load(open('/root/prac/spx.pkl','rb')); E={k:c for k,c in pickle.load(open('/root/sp/map.out','rb'))}; rs=lambda v,n:np.stack([np.interp((np.arange(n)+.5)*.02,np.arange(len(v))*.005,x) for x in np.asarray(v,float).reshape(len(v),-1).T],1); A=[];B=[];W=[]
    for n,s,q in X: e=E[n]['ema']; l=E[n]['loudness']; A.append(rs(np.c_[np.asarray(q['P'])[:,2:].reshape(len(q['P']),-1),q['j'],q['lips']],len(e))); B.append(e); W.append(l>.1*np.percentile(l,95))
    learn_map(A,B,W); KS=os.environ.get('KS','d2,d7,E,H').split(',')
    ROUNDS_=int(os.environ.get('ROUNDS','3')); import subprocess
    with get_context('spawn').Pool(4) as p:
        Rr=None
        for n in range(ROUNDS_):
            Rr=dict(p.map(job,[(k,None if Rr is None else Rr[k]) for k in KS],chunksize=1)); pickle.dump(Rr,open(OUTFILE_.replace('.pkl',f'_{n}.pkl'),'wb')); tg=OUTFILE_[:-4]; pickle.dump([(k,(r['y']/abs(r['y']).max()*.5).astype('float32'),16000) for k,r in Rr.items()],open(tg+'.in','wb')); subprocess.run(['/root/sp/.venv/bin/python','/root/sp/enc_only.py',tg+'.in',tg+'.out','4'],check=True,capture_output=True,cwd='/root/sp'); H=dict(pickle.load(open(tg+'.out','rb')))
            for k,r in Rr.items():          # what was heard, against the goal, corrects the aim of the next try
                h=H[k]['ema']; ti=r['t0']+(np.arange(len(r['goal']))+.5)*.02; h=np.stack([np.interp(ti,(np.arange(len(h))+.5)*.02,c) for c in h.T],1); c0=lambda x:x-x.mean(0); e=c0(r['goal'])-c0(h); r['heard']=h; r['aim']=c0(r['mapped'])+.7*np.clip(e,-1.,1.); print('try',n,k,'heard against goal %.2f'%np.mean([np.corrcoef(h[:,j],r['goal'][:,j])[0,1] for j in range(12)]),'mapped %.2f'%np.mean([np.corrcoef(r['mapped'][:,j],r['goal'][:,j])[0,1] for j in range(12)]),'jaw',np.abs(r['K']['j']).max().round(2),flush=True)
        pickle.dump(Rr,open(OUTFILE_,'wb'))
