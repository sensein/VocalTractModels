import sys; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0]); import numpy as np, scipy.ndimage as nd
S=pickle.load(open('/root/sp/dec.in','rb')); FW=pickle.load(open('/root/sp/filmwin.sp','rb')); spk=np.mean([c['spk_emb'] for _,c,_ in FW],0); print(spk.shape); V={}; rng=np.random.default_rng(3); q95=np.mean([np.percentile(c['loudness'],95) for _,c,_ in FW]); print('film loudness 95%',q95)
def loud(y): c=m.source_extractor(m.process_wavfiles(np.asarray(y,'float32')),{}); return np.asarray(c['loudness']).reshape(-1)
def dec(e,p,l): n=min(len(e),len(p),len(l)); return m.decode(e[:n].astype('float32'),p[:n].astype('float32')[:,None],l[:n].astype('float32')[:,None],spk.astype('float32'))
for s in S:
    l=loud(s['y']); l=l*q95/np.percentile(l,95); n=len(l); e=s['ema']; e=np.r_[e,np.repeat(e[-1:],max(n-len(e),0),0)][:n]; t=(np.arange(n)+.5)*.02; p=np.interp(t,np.arange(len(s['f0']))*.005,s['f0']); o=[x for x in S if x['key']!=s['key'] and x['key'][0]==s['key'][0]] ; oth=o[rng.integers(len(o))]['ema']; oth=np.stack([np.interp(np.linspace(0,1,n),np.linspace(0,1,len(oth)),c) for c in oth.T],1)
    b=np.arange(n)//10; perm=rng.permutation(b.max()+1); scr=np.concatenate([e[b==k] for k in perm]); scr=nd.gaussian_filter1d(scr,1.,axis=0)
    for nm,x in {'model movements':e,'movements of another sentence':oth,'scrambled in time':scr,'tongue and lips still':np.repeat(e.mean(0)[None],n,0),'mirrored':2*e.mean(0)-e}.items(): V.setdefault(nm,{})[s['key']]=dec(x,p,l)
for (k,c,y) in FW:
    i=k[1]; n=min(len(c['ema']),len(c['loudness'])); V.setdefault('film sound, rebuilt by SPARC',{})[('film',('picown',i))]=y; f=[s for s in S if s['key']==('film',('picown',i))][0]; e=f['ema']; V.setdefault('film movements traced, film pitch and loudness',{})[('film',('picown',i))]=dec(e,c['pitch'].reshape(-1),c['loudness'].reshape(-1))
pickle.dump(V,open('/root/sp/dec.out','wb'))
