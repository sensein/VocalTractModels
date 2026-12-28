"""Speech of SPARC from mapped movements. Pitch is the model's intended one, loudness is measured from the model's own sound, the same for all."""
import sys,glob; A=sys.argv[1:]; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0]); torch.set_num_threads(int(A[2])); FW=pickle.load(open('/root/sp/filmwin.sp','rb')); spk=np.mean([c['spk_emb'] for _,c,_ in FW],0).astype('float32'); q95=np.mean([np.percentile(c['loudness'],95) for _,c,_ in FW]); X={n:q for n,s,q in pickle.load(open('/root/prac/spx.pkl','rb'))}; E={k:c for k,c in pickle.load(open('/root/sp/map.out','rb'))}; V=[]; rng=np.random.default_rng(0); SET='r100'
def d(n,e): N=len(e); f=np.interp((np.arange(N)+.5)*.02,np.arange(len(X[n]['f0']))*.005,X[n]['f0']); l=E[n]['loudness'][:N]; l=l*q95/np.percentile(l,95); return m.decode(e.astype('float32'),f[:,None].astype('float32'),l[:,None].astype('float32'),spk)
for f in A[0].split(','):
    if f=='control':
        for n in E:
            if n[0]==SET: V.append((("SPARC's own reading",n[1],None),d(n,E[n]['ema']),16000)); e=E[n]['ema']; b=np.arange(len(e))//10; V.append((('own reading, scrambled',n[1],None),d(n,np.concatenate([e[b==j] for j in rng.permutation(b.max()+1)])),16000)); o=E[(SET,'d%d'%(1+int(n[1][1:])%8) if n[1][0]=='d' else 'ABCDEFGHA'['ABCDEFGH'.index(n[1])+1])]['ema']; V.append((('movements of another sentence',n[1],None),d(n,np.pad(o,((0,max(0,len(e)-len(o))),(0,0)),mode='edge')[:len(e)]),16000))
        continue
    N,S,O=pickle.load(open(f,'rb'))
    for k,P in O.items(): [V.append(((k,n[1],None),d(n,p),16000)) for n,p in zip(N,P) if n[0]==SET]
pickle.dump([(k,(y/abs(y).max()*.5).astype('float32'),fs) for k,y,fs in V],open(A[1],'wb')); print(len(V))
