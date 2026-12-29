"""Round trips of the map from the synthetic voice to Ken's range: numbers only, then through sound. Pitch contours are kept fixed (moved to each speaker's level); loudness and movement are read again each time."""
exec(open('/root/sp/match.py').read().split("if __name__=='__main__'")[0]); KEY=('d2','d7','E','H'); print('numbers only')
S0=np.concatenate([feats(OWN[k])[0] for k in KEY]); rng=np.random.default_rng(0)
for kind in ('offset','scale','affine'):
    A,b=KM[kind]; s=np.linalg.svd(A,compute_uv=False); o=[]
    for ty in ('float32','float64'):
        a,ai,c=A.astype(ty),np.linalg.inv(A).astype(ty),b.astype(ty); x=S0.astype(ty)
        for n in range(1000): x=(x@a+c-c)@ai
        o.append(abs(x-S0).max())
    x=S0.copy(); e=[]
    for n in range(5): x=(x@A+b+.3*rng.normal(size=x.shape)-b)@np.linalg.inv(A)+.3*rng.normal(size=x.shape); e.append(np.sqrt(((x-S0)**2).mean()))
    print(kind.ljust(7),'condition %.1f, stretches %.2f to %.2f'%(s[0]/s[-1],s[0],s[-1]),'| worst error after 1000 trips: float32 %.1e, float64 %.1e'%tuple(o),'| with noise of .3 at each reading:',np.round(e,2).tolist(),flush=True)
def level(l,q): return l*q/np.percentile(l,95)
mq=np.mean([np.percentile(OWN[k]['loudness'],95) for k in KEY]); mi=mich; out={}
fk=lambda f:f*KP/np.median(f)
def go(name,start,to,back,s1,s2,f1,f2,q1,q2,N=4):
    E={k:start[k][0] for k in start}; L={k:start[k][2] for k in start}; 
    for n in range(N):
        r=[];z=[];mn=[]
        for k in start:
            y=dec(to(E[k]),f1[k],level(L[k],q1),s1); e=read(y); l=loud20(y); y2=dec(back(e),f2[k],level(l,q2),s2); E[k]=read(y2); L[k]=loud20(y2); a=start[k][0]; m_=min(len(a),len(E[k])); w=start[k][2][:m_]>.1*np.percentile(start[k][2],95); u,v=E[k][:m_][w],a[:m_][w]; r.append([np.corrcoef(u[:,j],v[:,j])[0,1] for j in range(12)]); z.append(u.std(0)/v.std(0)); mn.append(u.mean(0)-v.mean(0))
            if n in (0,N-1): out[(('voice' if k in OWN else 'film',k),name+f' trip {n+1}')]=y2; out[(('voice' if k in OWN else 'film',k),name+f' trip {n+1}, there')]=y
        r,z,mn=np.mean(r,0),np.mean(z,0),np.mean(mn,0); print(name.ljust(34),'trip',n+1,'r %.2f size %.2f drift of the mean %.2f'%(r.mean(),z.mean(),np.sqrt((mn**2).mean())),'worst r',[(NM[j],round(r[j],2)) for j in np.argsort(r)[:2]],'drift',[(NM[j],round(mn[j],2)) for j in np.argsort(-abs(mn))[:2]],flush=True)
NM='TDx TDy TBx TBy TTx TTy LIx LIy ULx ULy LLx LLy'.split(); I=lambda e:e; V={k:feats(OWN[k]) for k in KEY}; fo={k:V[k][1] for k in KEY}; fK={k:fk(V[k][1]) for k in KEY}
print('through sound'); go('voice, own code only',V,I,I,mi,mi,fo,fo,mq,mq); go("to Ken and back, no map",V,I,I,spk,mi,fK,fo,kq,mq)
for kind in ('scale','affine'): A,b=KM[kind]; go('to Ken and back, '+kind,V,lambda e:e@A+b,lambda e:(e-b)@np.linalg.inv(A),spk,mi,fK,fo,kq,mq)
K0={i:feats(c) for i,(_,c,_) in enumerate(FW)}; fF={i:K0[i][1] for i in K0}; go("Ken's film, own code only",K0,I,I,spk,spk,fF,fF,kq,kq); pickle.dump(out,open('/root/sp/trips.pkl','wb'))
