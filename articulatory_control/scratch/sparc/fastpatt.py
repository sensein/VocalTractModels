"""The learned pattern at the natural voice's pace, and with its size of movement; and the natural movements slowed to the learned pattern's pace. Ken's speaker code throughout."""
exec(open('/root/sp/natdec.py').read().split("F=pickle.load")[0]); F=pickle.load(open('/root/sp/natf0.pkl','rb')); torch.set_num_threads(3)
from scipy.interpolate import interp1d
def res(x,n): return interp1d(np.linspace(0,1,len(x)),x,axis=0)(np.linspace(0,1,n)).astype('float32')
def dec(e,f,l): return np.asarray(m.decode(e.astype('float32'),f[:,None].astype('float32'),(l*q95)[:,None].astype('float32'),spk),float)
O={}
for k in ('d2','d7','E','H'):
    p=P[k]; c=R[('am_michael',k)]; l=c['loudness']/np.percentile(c['loudness'],95); on=np.flatnonzero(l>.03); a,b=on[0],on[-1]+1; n=b-a; N=len(p['ema']); e=res(p['ema'],n); g=c['ema'][a:b].std(0).mean()/p['ema'].std(0).mean(); O[('fast',k)]=dec(e+nat,res(p['f0'],n),res(p['l'],n)); mu=e.mean(0); O[('fastbig',k)]=dec(mu+g*(e-mu)+nat,res(p['f0'],n),res(p['l'],n))
    f=np.interp(np.arange(len(l))*.02+.01,F[('am_michael',k)][0],F[('am_michael',k)][1])[a:b]; f=np.exp(np.log(f)-np.log(f).mean()+np.log(p['f0'].mean())); O[('slow',k)]=dec(res(c['ema'][a:b],N),res(f,N),res(l[a:b],N))
s=pickle.load(open('/root/prac/pt4.pkl','rb'))
for v in ('fast','fastbig','slow'): pickle.dump({k:dict(s[k],y=O[(v,k)]) for k in s},open(f'/root/prac/x{v}.pkl','wb'))
