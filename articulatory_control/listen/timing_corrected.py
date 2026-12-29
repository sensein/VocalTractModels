"""The voice's stated lengths leave out part of the first sound and add the pause after the last. Corrected with the 92 sentences whose sound was kept."""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); import collections
exec(open('/root/prac/fitw.py').read().split("if __name__")[0]); st=collections.defaultdict(list); en=[]
for q in KK:
    if q.get('y') is None: continue
    y=q['y']; n=240; e=np.array([np.sqrt(np.mean(y[i:i+n]**2)) for i in range(0,len(y)-n,n)]); th=e.max()*.01; s=ttsdur.sounds(q); st[s[0][0]].append(s[0][1]-np.argmax(e>th)*.01); en.append(s[-1][1]+s[-1][2]-(len(e)-np.argmax(e[::-1]>th))*.01)
allm=np.mean(sum(st.values(),[])); first={k:np.mean(v) for k,v in st.items()}; last=np.mean(en)
def fixed(q,w):
    r,d=ttsdur.matched(q,w); d=d.copy(); s=ttsdur.sounds(q); d[0]+=first.get(s[0][0],allm); d[-1]=max(d[-1]-last,.04); return r,d
def scores(R): o=score(R); return {k:(float(v) if not isinstance(v,int) else v) for k,v in o.items()}
if __name__=='__main__':
    H,R=pickle.load(open('/root/prac/held.pkl','rb')); W2,(s2,R2)=pickle.load(open('/root/prac/fitw.pkl','rb'))
    for nm,I,RR in (('8 for the fit',TUNE,R2),('16 kept out',H,R)):
        f=[(*fixed(KK[i],words_(KK[i])),r[2],0) for i,r in zip(I,RR)]; print(nm,'controller',scores(f))
        for rate in (1.25,1.,.85): print(nm,'rule table',rate,scores([(*fixed(KK[i],words_(KK[i])),lens(timing(words_(KK[i]),rate=rate)[0]),0) for i in I]))
        ed=[(d[0],m[0],d[-1],m[-1]) for r,d,m,_ in f]; print('first and last sound, voice then controller, ms',(1000*np.nanmean(ed,0)).round())
    H,R=pickle.load(open('/root/prac/held.pkl','rb')); W2,(s2,R2)=pickle.load(open('/root/prac/fitw.pkl','rb'))
    def cut(x): r,d,m,_=x; return r[1:-1],d[1:-1],m[1:-1],0
    for nm,I,RR in (('fit',TUNE,R2),('kept out',H,R)):
        print('no first or last sound,',nm,'controller',scores([cut((*ttsdur.matched(KK[i],words_(KK[i])),r[2],0)) for i,r in zip(I,RR)])); print('   rule table .85',scores([cut((*ttsdur.matched(KK[i],words_(KK[i])),lens(timing(words_(KK[i]),rate=.85)[0]),0)) for i in I]))
    B=[]; rng=np.random.default_rng(0)
    for i,r in zip(H,R): w=words_(KK[i]); d=fixed(KK[i],w)[1]; B.append((d,r[2],lens(timing(w,rate=.85)[0])))
    def c(b,z): x=np.concatenate([q[0] for q in b]); y=np.concatenate([q[z] for q in b]); ok=~np.isnan(x); return np.corrcoef(np.log(x[ok]),np.log(np.maximum(y[ok],.01)))[0,1]
    print('controller minus table, kept out, corrected edges',np.percentile([(lambda b:c(b,1)-c(b,2))([B[j] for j in rng.integers(0,16,16)]) for _ in range(2000)],[2.5,50,97.5]).round(2))
