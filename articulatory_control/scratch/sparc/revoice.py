import sys; A=sys.argv[1:]; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0])
keys,V=pickle.load(open(A[0],'rb')); FW=pickle.load(open('/root/sp/filmwin.sp','rb')); spk=np.mean([c['spk_emb'] for _,c,_ in FW],0).astype('float32'); q95=np.mean([np.percentile(c['loudness'],95) for _,c,_ in FW]); O={}; E={}
for w in A[2:]:
    for k,y in zip(keys,V[w]): c=m.encode(np.asarray(y,'float32')/np.std(y)*.1); l=np.asarray(c['loudness']).reshape(-1,1); n=min(len(l),len(c['ema'])); O.setdefault(w,[]).append(m.decode(c['ema'][:n],np.asarray(c['pitch']).reshape(-1,1)[:n],(l*q95/np.percentile(l,95))[:n].astype('float32'),spk)); E.setdefault(w,[]).append({a:np.asarray(b) for a,b in c.items() if a in('ema','pitch','loudness','periodicity')})
pickle.dump((keys,{w+', revoiced':v for w,v in O.items()},E),open(A[1],'wb'))
