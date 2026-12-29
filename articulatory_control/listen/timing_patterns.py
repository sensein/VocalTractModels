"""Median sound lengths by kind in the held-out sentences: natural voice, controller, rule table at its best pace; and how sure the difference in agreement is (resampling sentences)."""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); import collections
exec(open('/root/prac/fitw.py').read().split("if __name__")[0]); H,R=pickle.load(open(sys.argv[1] if len(sys.argv)>1 and sys.argv[1].endswith('pkl') else '/root/prac/held.pkl','rb')); G=collections.defaultdict(lambda:[[],[],[]]); boot=[]
for i,(r,d,m,J) in zip(H,R):
    q=KK[i]; w=words_(q); ru=lens(timing(w,rate=.85)[0]); n=0
    for wi,(ph,st,c) in enumerate(w):
        for k,p in enumerate(ph):
            fin=wi==len(w)-1 and not any(x in VOW for x in ph[k+1:])
            if p in VOW:
                strong=k==st and c; g=['last vowel' if fin else 'strong vowel, not last' if strong else 'weak vowel']
                if strong and not fin: g+=['  strong, low' if p in ('æ','ɑ') else '  strong, high' if p in ('i','ɪ','u','ʊ') else '  strong, other']+(['  strong, before voiceless stop' if ph[k+1] in 'ptk' else '  strong, before voiced'] if k+1<len(ph) and ph[k+1] in 'ptkbdgzvn' else [])
            else: g=['voiceless fricative' if p in 'sʃ' else 'voiceless stop' if p in 'ptk' else 'voiced stop' if p in 'bdg' else 'other consonant']
            if not np.isnan(d[n]): [G[a][z].append(v) for a in g for z,v in enumerate((d[n],m[n],ru[n]))]
            n+=1
    boot.append((d,m,ru))
print('median ms: count, voice, controller, rule table')
for a,v in sorted(G.items()): print(a.ljust(32),len(v[0]),*[round(1000*float(np.median(x))) for x in v])
rng=np.random.default_rng(0); D=[]
def c(B,z): x=np.concatenate([b[0] for b in B]); y=np.concatenate([b[z] for b in B]); ok=~np.isnan(x); return np.corrcoef(np.log(x[ok]),np.log(np.maximum(y[ok],.01)))[0,1]
for _ in range(2000): B=[boot[j] for j in rng.integers(0,len(boot),len(boot))]; D.append(c(B,1)-c(B,2))
print('agreement, controller minus table (2.5, 50, 97.5%)',np.percentile(D,[2.5,50,97.5]).round(3))
