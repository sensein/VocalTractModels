import os,json,pickle,numpy as np; from scipy.io import wavfile
O='/mnt/project-files/ken-stevens-film/texture and movement/'; os.makedirs(O,exist_ok=True)
for n,f in (('1 Natural movements through SPARC','xmich'),('2 Learned pattern through SPARC, natural pace and size','xfastbig'),('3 Our model as before','xbase'),('4 Our model, new voice settings','xstack')):
    R=pickle.load(open(f'/root/prac/{f}.pkl','rb')); y=[]
    for k in ['d2','d7','E','H']: x=np.asarray(R[k]['y'],float); a=x[abs(x)>.02*abs(x).max()]; y+=[x/np.sqrt((a**2).mean())*.08,np.zeros(16000)]
    y=np.concatenate(y); y*=min(1,.95/abs(y).max()); wavfile.write(O+n+'.wav',16000,(y*32767).astype('int16')); print(n,round(len(y)/16000,1),round(abs(y).max(),2))
