import sys; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0])
K,P=pickle.load(open('/root/sp/state.pkl','rb')); FW=pickle.load(open('/root/sp/filmwin.sp','rb')); spk=np.mean([c['spk_emb'] for _,c,_ in FW],0).astype('float32'); q95=np.mean([np.percentile(c['loudness'],95) for _,c,_ in FW]); R={(k,n):q for k,n,q in pickle.load(open('/root/prac/inputs.pkl','rb'))}; V={'state':[],'state, scrambled':[]}; rng=np.random.default_rng(0)
for k,p in zip(K,P):
    n=len(p); f=np.asarray(R[k]['f0'],float); f=np.interp((np.arange(n)+.5)*.02,np.arange(len(f))*.005,f); l=np.exp(p[:,12])-.02; l=np.clip(l*q95/np.percentile(l,95),.0,None); d=lambda e:m.decode(e.astype('float32'),f[:,None].astype('float32'),l[:,None].astype('float32'),spk); V['state'].append(d(p[:,:12])); b=np.arange(n)//10; V['state, scrambled'].append(d(np.concatenate([p[b==j,:12] for j in rng.permutation(b.max()+1)])))
pickle.dump((K,V),open('/root/prac/vst.pkl','wb'))
