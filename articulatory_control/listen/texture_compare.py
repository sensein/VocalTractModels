import sys; sys.path.insert(0,'/root/prac'); from room import *
R=pickle.load(open('/root/prac/tex7.pkl','rb')); K=('d2','d7','E','H'); S={}; out={}
B={k:r for n,k,r in pickle.load(open('/root/prac/tex.pkl','rb')) if n=='base'}; S['base']=out['base']={k:finish(B[k]['raw'],True) for k in K}; seg={k:B[k]['seg'] for k in K}
for n in ('stack','stack fric'):
    q={k:finish(r['raw'],True) for m,k,r in R if m==n}; out[n]=q; out[n+' cut']={k:cut(y,7) for k,y in q.items()}; out[n+' cut room']={k:room(cut(y,7),.2,10) for k,y in q.items()}
table({n:[(q[k],16000) for k in K] for n,q in out.items()})
D=pickle.load(open('/root/prac/natdec.pkl','rb'))
for n,f in (('base','xbase'),('stack cut room','xstack')): pickle.dump({k:dict(y=out[n][k],seg=seg[k],acc=B[k]['acc']) for k in K},open(f'/root/prac/{f}.pkl','wb'))
for v,f in (('am_michael','xmich'),('am_fenrir','xfen')): pickle.dump({k:dict(y=D[(v,k)],seg=seg[k],acc=B[k]['acc']) for k in K},open(f'/root/prac/{f}.pkl','wb'))
