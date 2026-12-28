import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']; import gennet3 as G,draw_v,torch,pickle,json,numpy as np; TX=json.load(open('/root/prac/sentences.json')); N=[]; O={}
for s in torch.load('/root/prac/gennet3.pt'): n=G.Net(5*len(G.PH)+24); n.load_state_dict(s); n.eval(); N.append(n)
for k in TX:
    d,m=G.make(N,draw_v.words(TX[k]),gain=1.2); ed=.15+np.r_[0,np.cumsum(d)]; tc=np.concatenate([a+(np.arange(G.M)+.5)/G.M*(b-a) for a,b in zip(ed[:-1],ed[1:])]); t=np.arange(0,ed[-1]+.2,.02)+.01; c=np.stack([np.interp(t,tc,x) for x in m.reshape(-1,14).T],1); f=106*2**(np.interp(t,tc,np.convolve(np.pad(m[:,:,12].reshape(-1)*3,4,'edge'),np.ones(9)/9,'valid'))/12); l=10**c[:,13]; l*=np.clip((t-ed[0]+.02)/.03,0,1)*np.clip((ed[-1]+.05-t)/.05,0,1); O[k]=dict(ema=c[:,:12],f0=f,l=l,ed=ed)
pickle.dump(O,open('/root/sp/patt.pkl','wb'))
