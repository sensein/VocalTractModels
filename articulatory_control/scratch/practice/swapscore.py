import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']; import pickle,subprocess,numpy as np; from film.phone_score import *; from film.sentences import SEG; from scipy.io import wavfile
O=pickle.load(open('/root/sp/swapfilm.pkl','rb')); J=[(k,(y/abs(y).max()*.5).astype('float32'),16000) for k,y in O.items()]; pickle.dump(J,open('/root/cw/sf.in','wb')); D={}
for m in ('pasketti','adult'):
    subprocess.run(['/root/cw/.venv/bin/python','/root/cw/phones.py','/root/cw/sf.in',f'/root/cw/sf.{m}',m],check=True,capture_output=True)
    for (f,n),h,_ in pickle.load(open(f'/root/cw/sf.{m}','rb'))['out']: D.setdefault(n,{}).setdefault(m,[]).append(per(norm([p for p,*_ in SEG[f[1]] if not p.endswith('+')],1),norm(h)))
e=lambda x:100*np.sum([sum(q[:3]) for q in x])/np.sum([q[3] for q in x]); [print(n.ljust(42),'%2.0f/%2.0f'%(e(v['pasketti']),e(v['adult']))) for n,v in D.items()]
P='/mnt/project-files/ken-stevens-film/sparc against film/'; import os; os.makedirs(P,exist_ok=True)
for a,n in (("Ken's own","1 Ken, rebuilt by SPARC"),('our pitch','2 Only our pitch'),('our intensity','3 Only our intensity'),('our movements','4 Only our movements'),('all ours',"5 All three ours, Ken's voice"),('our model itself','6 Our model itself'),('traced from the film, through the map','7 Movements traced from the film')):
    y=[]
    for i in (0,1): x=O[(('film',i),a)]; v=x[abs(x)>.02*abs(x).max()]; y+=[x/np.sqrt((v**2).mean())*.08,np.zeros(16000)]
    y=np.concatenate(y); y*=min(1,.95/abs(y).max()); wavfile.write(P+n+'.wav',16000,(y*32767).astype('int16'))
