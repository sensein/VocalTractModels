"""One part of ours at a time in SPARC's code of Ken's film sentences."""
import sys; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0]); torch.set_num_threads(2); S3=pickle.load(open('/root/sp/st3f.out','rb')); FW=pickle.load(open('/root/sp/filmwin.sp','rb')); T0=[(47.005,46.935),(52.1,52.03)]; O={}
dec=lambda e,f,l,s:np.asarray(m.decode(e.astype('float32'),f[:,None].astype('float32'),l[:,None].astype('float32'),s.astype('float32')),float)
for i,(k,c,y) in enumerate(FW):
    e=c['ema']; n=len(e); f=c['pitch'].ravel()[:n]; l=c['loudness'].ravel()[:n]; s=c['spk_emb']; d=T0[i][0]-T0[i][1]
    for mod in ('picown','v3'):
        q=S3[(mod,i)]; sh=lambda x,o:np.interp(np.arange(n)*.02+d+o,np.arange(len(x))*.02+o,x); E=np.stack([sh(x,.01) for x in q['ema'].T],1); F=sh(q['pitch'].ravel(),.01); L=sh(q['loudness'].ravel(),0); L=L*np.percentile(l,95)/np.percentile(L,95)
        for nm,a in {"Ken's own":(e,f,l),'our pitch':(e,F,l),'our intensity':(e,f,L),'our movements':(E,f,l),'all ours':(E,F,L),'all ours, own code':(E,F,L)}.items(): O[(('film',i),nm if mod=='picown' else nm+' v3')]=dec(*a,s if 'code' not in nm else q['spk_emb'])
    x=[x for kk,x,_ in pickle.load(open('/root/cw/filmwin.in','rb'))][i]; O[(('film',i),'original')]=np.asarray(x,float); J={kk:x for kk,x,_ in pickle.load(open('/root/sp/st3.in','rb'))}; yy=J[('picown',i)]; a=int(d*16000); O[(('film',i),'our model itself')]=np.asarray(yy[a:a+len(x)],float)
pickle.dump(O,open('/root/sp/swapfilm.pkl','wb')); print(len(O))
Q=pickle.load(open('/root/prac/st_map.pkl','rb'))['PK']; R=pickle.load(open('/root/prac/st.pkl','rb'))
for i,(k,c,y) in enumerate(FW):
    e=c['ema']; n=len(e); f=c['pitch'].ravel()[:n]; l=c['loudness'].ravel()[:n]; t=T0[i][0]+(np.arange(n)+.5)*.02
    for a,b in (('raw','traced from the film, through the map'),('picown','fitted to the film, through the map')): O[(('film',i),b)]=dec(np.stack([np.interp(t,R[i]['t'],x) for x in Q[i][a].T],1),f,l,c['spk_emb'])
pickle.dump(O,open('/root/sp/swapfilm.pkl','wb'))
