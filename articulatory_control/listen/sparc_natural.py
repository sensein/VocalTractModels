"""Natural voices' own movements, played by SPARC with Ken's speaker code: with the voice's own pitch and loudness, and mixed with the learned pattern part by part."""
import sys; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0]); FW=pickle.load(open('/root/sp/filmwin.sp','rb')); spk=np.mean([c['spk_emb'] for _,c,_ in FW],0).astype('float32'); q95=np.mean([np.percentile(c['loudness'],95) for _,c,_ in FW]); R=dict(pickle.load(open('/root/sp/nat.out','rb'))); nat=np.mean([c['ema'].mean(0) for k,c in pickle.load(open('/root/sp/ran.out','rb'))],0); P=pickle.load(open('/root/sp/patt.pkl','rb')); O={}
print({k:(np.asarray(v).shape) for k,v in R[('am_michael','d2')].items()}, {k:np.shape(v) for k,v in P['d2'].items()})
F=pickle.load(open('/root/sp/natf0.pkl','rb')); torch.set_num_threads(3)
for v in ('am_michael','am_fenrir'):
    for k in ('d2','d7','E','H'):
        c=R[(v,k)]; e=np.asarray(c['ema']); n=len(e); f=np.interp(np.arange(n)*.02+.01,F[(v,k)][0],F[(v,k)][1]); f=np.exp(np.log(f)-np.log(f).mean()+np.log(np.mean(P[k]['f0']))); l=np.asarray(c['loudness']); l=l/np.percentile(l,95)*q95
        O[(v,k)]=np.asarray(m.decode(e.astype('float32'),f[:,None].astype('float32'),l[:,None].astype('float32'),spk),float)
        if v=='am_michael':
            mu=e.mean(0); O[('smaller',k)]=np.asarray(m.decode((mu+.84*(e-mu)).astype('float32'),f[:,None].astype('float32'),l[:,None].astype('float32'),spk),float)
pickle.dump(O,open('/root/prac/natdec.pkl','wb')); print(len(O))
