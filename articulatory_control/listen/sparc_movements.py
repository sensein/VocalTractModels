"""Movements of the model to SPARC's channels, and sets for decoding, with controls."""
import sys; sys.path.insert(0,'/root/prac'); exec(open('/root/prac/sp2.py').read().split("print('correlation")[0]); from scipy import ndimage
GR={0:[9,10,11,12],2:[13,14,15,16],4:[16,17,18,19]}
def feats(q,n,ch):
    if ch<=4: v=np.concatenate([q['P'][:,k] for k in GR[ch]],1)
    elif ch==6: v=q['j']
    else: v=np.c_[q['j'],q['lips']]
    return rs(v,n)
def mapper(tr,l=8.): F={ch:fit(np.concatenate([feats(D[i][0],len(D[i][1]),ch)[ok[i]] for i in tr]),np.concatenate([D[i][1][ok[i]][:,ch:ch+2] for i in tr]),l) for ch in range(0,12,2)}; return lambda q,n:np.concatenate([F[c](feats(q,n,c)) for c in range(0,12,2)],1)
if __name__=='__main__':
    for i in (0,1): e=mapper([1-i])(D[i][0],len(D[i][1])); print('sentence',i+1,'left out, correlation per channel',cc(e[ok[i]],D[i][1][ok[i]]).round(2))
    inp={(k,n):q for k,n,q in pickle.load(open('/root/prac/inputs.pkl','rb'))}; keys,V=pickle.load(open('/root/prac/v1.pkl','rb')); M=mapper([0,1]); S=[]; rng=np.random.default_rng(1)
    # loudness is taken later from the model's own sound
    for (k,n),y in zip(keys,V['ours']):
        if k=='item' or (k,n) not in P: continue
        q=P[(k,n)]; N=len(q['P'])*5//20; e=(mapper([1-n[1]]) if k=='film' else M)(q,N); f=np.asarray(inp[(k,n)]['f0'],float); S.append(dict(key=(k,n),ema=e,f0=f,y=y))
    ks=[s['key'] for s in S]
    pickle.dump(S,open('/root/sp/dec.in','wb')); print(len(S),S[0]['ema'].shape)
