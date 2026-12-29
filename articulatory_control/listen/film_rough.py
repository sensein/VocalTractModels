"""The film's two sentences without smoothing over time: (frames) the surface of each single frame straight into the airway, joined by straight lines in time; (fit) the tongue model fitted to those frames without a penalty on changes of its commands. Muscles, jaw, and tissue keep their own dynamics in the fit."""
import sys,os; sys.path.insert(0,'/root/ac'); ARGS=sys.argv[1:]; sys.argv=['x','none']; import film.shared_tongue as ST; from film.contour import even; import film.outline as OL_
import numpy as np; Zf=np.load('/root/ac/data/film/tongue_free_all.npz')['raw']; RAW=np.array(ST.LINE,float).copy()
for k in range(len(RAW)):
    p=Zf[k][:40]; n=24+int(p[24:,0].argmax())+1; RAW[k]=np.vstack([even(p[:n],40),RAW[k][40:]])
SMO=np.array(ST.LINE,float).copy()
import film.tongue_fit_sound as T; from film.tongue_fit_sound import *; NAMES={0:'0',1:'1'}
def P_of(K): return np.array(jax.vmap(surface)(f4(K['z'])))
def from_frames(K,si,line):
    """The model's points moved onto the traced line of each frame, and joined by straight lines between frames."""
    P=P_of(K); c=K['case']; tc=c['t0']+np.arange(len(P))*DT; lag=LAGS[si]; k=np.arange(len(line)); ts=(k+48)/FPS; ts=ts+np.array([float(lag.at(x)) for x in ts]); u=(ts>tc[0]-.1)&(ts<tc[-1]+.1); k=k[u]; ts=ts[u]; at=lambda t:np.stack([np.interp(t,tc,P[:,i,d]) for i in range(P.shape[1]) for d in (0,1)],1).reshape(len(t),-1,2); Q=at(ts); near=jax.jit(jax.vmap(lambda p,l:nearest(p,l)[0])); M=np.array(near(f4(Q[:,:NT]),f4(cm(line[k])[:,:40]))); Q[:,:NT]=M; return np.stack([np.interp(tc,ts,Q[:,i,d]) for i in range(Q.shape[1]) for d in (0,1)],1).reshape(len(tc),-1,2)
def airway_points(K,P,si):
    q=Q_[si]; t=q['t0']+np.arange(len(q['x']))*.005; tc=K['case']['t0']+np.arange(len(P))*DT; at=lambda v:f4(np.stack([np.interp(t,tc,x) for x in np.asarray(v).T],1)); lips,lh=extras(t,LAGS[si]); a,b=(at(v[:,None])[:,0] for v in K['unseen']); g=f4(K['g']); X=at(P.reshape(len(P),-1)).reshape(len(t),-1,2); (A,L),_=jax.jit(jax.vmap(lambda p,j,l,h:tract(p[:NT],jaw(j),h,l)))(X,at(K['j']),f4(lips),f4(lh)); return np.array(jax.vmap(lambda A,a,b:extra(A,a,b,g))(A,a,b)),np.array(L)
if __name__=='__main__':
    si=int(ARGS[0]); mode=ARGS[1]; K0=pickle.load(open(f'{DATA}/fitsound_picown_{si}.pkl','rb')); OUT={}
    if mode=='frames':
        import film.say as FS; rule=FS.constrict
        for nm,line in (('smooth lines',SMO),('single frames',RAW),('single frames, closures from the picture',RAW)):
            if 'picture' in nm: FS.constrict=lambda A,si,side=.4:np.maximum(np.asarray(A)-.006,0.)
            P=from_frames(K0,si,line); A,L=airway_points(K0,P,si); _,vf,nose=constants(f4(K0['g'])); y,o=say(si,A,L,vel=Q_[si]['x'][:,8]*float(vf),nose=(np.array(nose),td.NOSE_L)); OUT[nm]=dict(y=y,P=P,A=A)
    else:
        ST.LINE=RAW; T.LINE=RAW; src=__import__('inspect').getsource(T.fit).replace('+ .02 * (jnp.diff(q[\'P\'], axis=0) ** 2).sum(1).mean()','+ float(DIF) * (jnp.diff(q[\'P\'], axis=0) ** 2).sum(1).mean()'); assert 'DIF' in src; T.__dict__['DIF']=float(ARGS[2]); exec(compile(src,'fit','exec'),T.__dict__); K=T.fit(si,1.,0.,n=int(ARGS[4]) if len(ARGS)>4 else 350,KN=int(ARGS[3]),fixed=K0['g'],start=K0); K.update({a:K0[a] for a in ('unseen','lw','under','s')}); A,L,(y,o)=say_fit(K,si); OUT['fit']=dict(y=y,P=P_of(K),A=A,K=K)
    pickle.dump(OUT,open(f'/root/prac/rough_{mode}_{si}'+('_'+ARGS[2]+'_'+ARGS[3] if mode=='fit' else '')+'.pkl','wb')); print('ok',mode,si)
