"""SPARC's reading of sounds: the twelve channels only (its pitch tracker is slow and not needed), with loudness measured here."""
import sys,time; A=sys.argv[1:]; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0]); torch.set_num_threads(int(A[2]) if len(A)>2 else 4); J=pickle.load(open(A[0],'rb')); O=[]; t0=time.time()
for k,x,fs in J:
    x=np.asarray(x,'float32'); w=m.process_wavfiles(x)
    with torch.no_grad(): o=m.inverter(w,{},include_acoustics=False)
    e=np.asarray(o['ema']); e=e[0] if e.ndim==3 else e; n=len(e); l=np.array([np.sqrt(np.mean(x[max(0,int((i+.5)*320-320)):int((i+.5)*320+320)]**2)+1e-12) for i in range(n)]); O.append((k,dict(ema=e,loudness=l))); print(len(O),k,e.shape,round(time.time()-t0,1),flush=True)
pickle.dump(O,open(A[1],'wb')); print('done')
