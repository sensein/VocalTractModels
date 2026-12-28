"""The rule-timed sentences again, same movements and lengths, only the pitch from the joint pattern."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']
from control.speak import *; import json
def job(a):
    k,r,f0=a; T=len(r['K']['z']); y,o=voice_it(r['K'],r['seg'],r['acc'],T,f0,speaker(),rounds=4); return k,dict(y=finish(y),seg=r['seg'],acc=r['acc'],f0=f0)
if __name__=='__main__':
    from multiprocessing import get_context
    import gennet2 as G,draw_v,torch,move; TX=json.load(open('/root/prac/sentences.json')); N=[]; R=pickle.load(open('/root/prac/r100.pkl','rb')); J=[]
    for s in torch.load('/root/prac/gennet2.pt'): n=G.Net(5*len(G.PH)+24); n.load_state_dict(s); n.eval(); N.append(n)
    for k in 'd2,d7,E,H'.split(','):
        r=R[k]; ed=move.edges_model(r['seg']); w=draw_v.words(TX[k]); _,m=G.make(N,w,gain=1.2,d=np.diff(ed)); T=len(r['K']['z']); t=np.concatenate([a+(np.arange(G.M)+.5)/G.M*(b-a) for a,b in zip(ed[:-1],ed[1:])]); J.append((k,r,106*2**(np.interp(np.arange(T)*DT,t,ndimage.gaussian_filter1d(m[:,:,12].reshape(-1)*3,3))/12)))
    with get_context('spawn').Pool(4) as p: pickle.dump(dict(p.map(job,J)),open('/root/prac/rp.pkl','wb'))
