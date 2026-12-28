"""The voice's lengths (two voices averaged) on our sounds, each sentence as long as the controller made it."""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
from control.choose_time import *; import ttsdur,draw_v; TXT=json.load(open('/root/prac/sentences.json')); KK=pickle.load(open('/root/tts/kk.pkl','rb')); C=pickle.load(open('/root/prac/ct2.pkl','rb')); O={}
for k,t in TXT.items():
    w=draw_v.words(t); L=np.array([ttsdur.matched(q,w)[1] for q in KK if q.get('key')==k]); d=np.nanmean(L,0); seg,_=timing(w,rate=.85); g=[]
    for s in seg: g[-1].append(s) if s[0].endswith('+') else g.append([s])
    r=np.array([x[-1][2]-x[0][1] for x in g]); d=np.where(np.isnan(d),r,d); tot=C[k]['seg'][-1][2]-C[k]['seg'][0][1]; d*=tot/d.sum(); t0=.15; s2=[]
    for x,y,z in zip(g,d,r):
        for p,a,b in x: e=t0+(b-a)*y/z; s2.append((p,t0,e)); t0=e
    st=[a for a in C[k]['acc']]; n=[i for i,(p,a,b) in enumerate([s for s in C[k]['seg'] if not s[0].endswith('+')]) if any(abs(a-x[0])<1e-6 for x in st)]; v=[s for s in s2 if not s[0].endswith('+')]; O[k]=dict(seg=s2,acc=[(v[i][1],v[i][2]) for i in n])
pickle.dump(O,open('/root/prac/voicesrc.pkl','wb')); print(' '.join(f'{p}:{1000*(b-a):.0f}' for p,a,b in O['d2']['seg']),O['d2']['acc'],C['d2']['acc'])
