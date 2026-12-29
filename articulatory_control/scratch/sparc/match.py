"""The synthetic voice in Ken's voice: which step makes it unclear. And round trips through sound."""
import sys; ARG=sys.argv[1:]; sys.argv=['x']; exec(open('/root/sp/abl.py').read().split("O={}\n")[0]); torch.set_num_threads(3); KM=pickle.load(open('/root/prac/kenmap.pkl','rb')); KP=np.exp(np.mean([np.log(np.median(c['pitch'][c['periodicity']>.6])) for _,c,_ in FW])); mich=np.mean([c['spk_emb'] for c in OWN.values()],0)
def app(k,e): A,b=KM[k]; return e@A+b
def feats(c): f=c['pitch'].ravel(); l=c['loudness'].ravel(); n=min(len(c['ema']),len(f),len(l)); return c['ema'][:n],f[:n],l[:n]
def loud20(y): x=m.process_wavfiles(np.asarray(y,'float32')).input_values; return m.source_extractor.intensity_model(x).cpu().numpy().ravel()
def read(y):
    x=np.asarray(y,'float32'); w=m.process_wavfiles(x)
    with torch.no_grad(): o=m.inverter(w,{},include_acoustics=False)
    e=np.asarray(o['ema']); return e[0] if e.ndim==3 else e
if __name__=='__main__':
    print('Ken pitch median',KP.round(1),'loudness 95%',kq.round(2)); O={}
    for k,c in OWN.items():
        e,f,l=feats(c); n=len(e); x=OX[k]; mf=myf(x,n); ml=myl(x,n); ml=ml*np.percentile(l,95)/np.percentile(ml,95); r=KP/np.median(mf); lk=kq/np.percentile(l,95); K=('voice',k); O[(K,'original')]=np.asarray(x,float); O[(K,'0b own voice')]=dec(e,f,l,c['spk_emb']); O[(K,'own voice, my pitch and loudness')]=dec(e,mf,ml,c['spk_emb'])
        for kind in ('none','offset','scale','affine'): O[(K,"Ken's code, "+kind)]=dec(app(kind,e),f*r,l*lk,spk)
        O[(K,'old recipe (file 1)')]=dec(e-e.mean(0)+nat,mf*r,ml*lk,spk)
    for i,(k,c,y) in enumerate(FW): O[(('film',i),'original')]=np.asarray(FX[i],float); O[(('film',i),'film rebuilt')]=np.asarray(y,float)
    H={k:read(y) for k,y in O.items() if k[1]!='original'}; ask={}
    for (K,nm),h in H.items():          # is what was asked for heard again?
        if K[0]!='voice': continue
        e=feats(OWN[K[1]])[0]; w=OWN[K[1]]['loudness'].ravel()[:len(e)]>.15; kind=nm.split(', ')[-1]; a=app(kind,e) if kind in KM and kind!='nat' and nm.startswith("Ken") else e; n=min(len(a),len(h)); w=w[:n]; ask.setdefault(nm,[]).append((np.mean([np.corrcoef(a[:n][w,j],h[:n][w,j])[0,1] for j in range(12)]),np.sqrt(((a[:n][w]-h[:n][w])**2).mean())))
    for nm,v in ask.items(): print(nm.ljust(36),'heard again r %.2f, off by %.2f'%tuple(np.mean(v,0)))
    pickle.dump(O,open('/root/sp/match.pkl','wb'))
