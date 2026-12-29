"""The unclear files again, with SPARC's own loudness and its timing, no map and with the offset; the relearned network in its own voice and in Ken's."""
exec(open('/root/sp/match.py').read().split("if __name__=='__main__'")[0]); from collections import defaultdict; O={}
off=KM['offset'][1]; mq=np.mean([np.percentile(c['loudness'],95) for c in OWN.values()]); mf0=np.exp(np.mean([np.log(np.median(myf(OX[k],len(c['ema'])))) for k,c in OWN.items()])); nm_=np.concatenate([c['ema'] for c in OWN.values()]).mean(0)
def net(mv,s,f0,q,b=0.):
    n=len(mv)//2; t=(np.arange(len(mv))+.5)*.01; te=(np.arange(n)+.5)*.02; tl=np.arange(n)*.02; I=lambda c,x:np.interp(x,t,c); e=np.stack([I(c,te) for c in mv[:,:12].T],1)+nat+b; return dec(e,f0*2**(I(mv[:,12],te)*3/12),np.clip(10**I(mv[:,13],tl)-1e-3,0,None)*q,s)
for src in ('mt2','ms2'):
    C=pickle.load(open(f'/root/prac/{src}.pkl','rb')); C.pop('lengths',None)
    for (kind,s,k),c in C.items():
        if s: continue
        r=lambda y:dict(y=y,seg=[('x',float(a),float(b)) for a,b in zip(c['ed'][:-1],c['ed'][1:])]); O.setdefault(f'{src}_{kind}_own',{})[k]=r(net(c['m'],mich,mf0,mq)); O.setdefault(f'{src}_{kind}_ken',{})[k]=r(net(c['m'],spk,KP,kq)); O.setdefault(f'{src}_{kind}_kenoff',{})[k]=r(net(c['m'],spk,KP,kq,off))
R=pickle.load(open('/root/prac/mr2.pkl','rb'))
for (kind,s,k),c in R.items(): r=lambda y:dict(y=y,seg=[('x',float(a),float(b)) for a,b in zip(c['ed'][:-1],c['ed'][1:])]); O.setdefault('real_own',{})[k]=r(net(c['m'],mich,mf0,mq)); O.setdefault('real_ken',{})[k]=r(net(c['m'],spk,KP,kq)); O.setdefault('real_kenoff',{})[k]=r(net(c['m'],spk,KP,kq,off))
for n,v in O.items(): pickle.dump(v,open(f'/root/prac/cl_{n}.pkl','wb'))
print(list(O),len(O['real_own']))
