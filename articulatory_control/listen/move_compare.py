"""cmpmove.py a.pkl b.pkl ...: agreement with the natural voices' movements (read by SPARC), sizes, over the sentences each file has."""
import sys; FS_=sys.argv[1:]; sys.path.insert(0,'/root/prac'); import subprocess; import move; from move import *
J=[]; Rs={f:pickle.load(open(f,'rb')) for f in FS_}
for f,R in Rs.items(): [J.append(((f,k),(np.asarray(r['y'])/abs(np.asarray(r['y'])).max()*.5).astype('float32'),16000)) for k,r in R.items()]
import os; tag=f'/root/sp/c{os.getpid()}'; pickle.dump(J,open(tag+'.in','wb')); subprocess.run(['/root/sp/.venv/bin/python','/root/sp/enc_only.py',tag+'.in',tag+'.out','4'],check=True,capture_output=True,cwd='/root/sp'); C={k:c['ema'] for k,c in pickle.load(open(tag+'.out','rb'))}; os.remove(tag+'.in'); os.remove(tag+'.out'); z=lambda X:X-X.mean(0)
for f,R in Rs.items():
    ks=list(R); A=np.concatenate([z(warp(C[(f,k)],edges_model(R[k]['seg']))[0]) for k in ks]); o=[]
    for v in ('am_michael','am_fenrir'): B=np.concatenate([z(warp(*D[(v,k)][:2])[0]) for k in ks]); o.append([np.corrcoef(A[:,j],B[:,j])[0,1] for j in range(12)]); sd=B.std(0)
    print(f.split('/')[-1].ljust(16),len(ks),'agree %.2f %.2f'%(np.mean(o[0]),np.mean(o[1])),'x %.2f y %.2f'%(np.mean(np.array(o)[:,[0,2,4]]),np.mean(np.array(o)[:,[1,3,5]])),'size of tongue x, y against the voice %.2f %.2f'%((A.std(0)/sd)[[0,2,4]].mean(),(A.std(0)/sd)[[1,3,5]].mean()))
