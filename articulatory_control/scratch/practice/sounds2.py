import os,json,pickle,numpy as np; from scipy.io import wavfile
O='/mnt/project-files/ken-stevens-film/joint pattern/'; os.makedirs(O,exist_ok=True)
for n,f in (('1 Rule table, 20 percent faster','r100_4'),('2 Same, with learned pitch','rp'),('3 Joint pattern in our model','j3'),("4 Joint pattern through SPARC, Ken's voice",'pt')):
    R=pickle.load(open(f'/root/prac/{f}.pkl','rb')); y=[]
    for k in ['d2','d7','E','H']: x=np.asarray(R[k]['y'],float); a=x[abs(x)>.02*abs(x).max()]; y+=[x/np.sqrt((a**2).mean())*.08,np.zeros(16000)]
    y=np.concatenate(y); y*=min(1,.95/abs(y).max()); wavfile.write(O+n+'.wav',16000,(y*32767).astype('int16')); print(n,round(len(y)/16000,1),round(abs(y).max(),2))
