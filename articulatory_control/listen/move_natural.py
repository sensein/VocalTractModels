"""The same sentences from the natural voices and from our model, read by SPARC, lined up sound by sound: how do the movements differ? Channels are SPARC's normalized units."""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']; import pickle,numpy as np,ttsdur,draw_v,json
E={k:c for f in ('nat.out','map.out') for k,c in pickle.load(open('/root/sp/'+f,'rb'))}; KK=pickle.load(open('/root/tts/kk.pkl','rb'))[220:]; TX=json.load(open('/root/prac/sentences.json')); NAME='TDx TDy TBx TBy TTx TTy LIx LIy ULx ULy LLx LLy'.split()
def edges_voice(q):
    w=draw_v.words(TX[q['key']]); r,d=ttsdur.matched(q,w); s=ttsdur.sounds(q); t=s[0][1]-.04; e=[t]; tot=None
    for x in d: e.append(e[-1]+(x if x==x else .06))
    return np.array(e),r          # last end includes the pause
def edges_model(seg): o=[]; [o.append(b) if False else None for _ in ()]; S=[]; [S.append([a,b]) if not p.endswith('+') else S[-1].__setitem__(1,b) for p,a,b in seg]; return np.array([s[0] for s in S]+[S[-1][1]])
def warp(e,ed,M=8):          # M samples per sound, last sound left out
    t=np.concatenate([np.linspace(a,b,M,endpoint=False) for a,b in zip(ed[:-2],ed[1:-1])]); T=(np.arange(len(e))+.5)*.02; return np.stack([np.interp(t,T,c) for c in e.T],1),t
D={}
for q in KK: ed,r=edges_voice(q); D[(q['voice'],q['key'])]=(E[(q['voice'],q['key'])]['ema'],ed,r)
for f in ('vl','r100','ct4'):
    for k,r in pickle.load(open(f'/root/prac/{f}.pkl','rb')).items(): D[(f,k)]=(E[(f,k)]['ema'],edges_model(r['seg']),D[('am_michael',k)][2])
if __name__=='__main__':
    ks=list(TX); W={n:{k:warp(*D[(n,k)][:2]) for k in ks} for n in ('am_michael','am_fenrir','vl','r100','ct4')}; z=lambda X:X-X.mean(0)
    print('correlation of the movements after lining up the sounds'); print(' '*24,' '.join(f'{n:>5}' for n in NAME),' mean')
    for a,b in (('am_michael','am_fenrir'),('vl','am_michael'),('vl','am_fenrir'),('r100','am_michael'),('ct4','am_michael')):
        A=np.concatenate([z(W[a][k][0]) for k in ks]); B=np.concatenate([z(W[b][k][0]) for k in ks]); c=[np.corrcoef(A[:,j],B[:,j])[0,1] for j in range(12)]; print((a+' '+b).ljust(24),' '.join('%5.2f'%x for x in c),' %.2f'%np.mean(c))
    print('size of the movements (standard deviation) and speed (units per s, mean)')
    for n in W: X=np.concatenate([z(W[n][k][0]) for k in ks]); v=np.concatenate([abs(np.diff(D[(n,k)][0][int(D[(n,k)][1][0]/.02):int(D[(n,k)][1][-2]/.02)],axis=0))/.02 for k in ks]); print(n.ljust(11),'size',X.std(0).round(2).tolist(),'speed',v.mean(0).round(1).tolist())
    # lag: how much earlier the model's channel must be read to agree best with the voice
    print('best shift of ours against the voice, ms (positive: ours is late)')
    for n in ('vl','r100','ct4','am_fenrir'):
        o=[]
        for j in range(12):
            best=[]
            for s in np.arange(-.08,.081,.01):
                a=[];b=[]
                for k in ks: e,ed,_=D[(n,k)]; a.append(z(warp(e,ed+s)[0])[:,j]); b.append(z(W['am_michael'][k][0])[:,j])
                best.append((np.corrcoef(np.concatenate(a),np.concatenate(b))[0,1],s))
            o.append(int(round(1000*max(best)[1])))
        print(n.ljust(11),dict(zip(NAME,o)))
