"""Before and after files: one file per version, the same sentences in the same order, 1 s apart, at equal loudness. sounds.py final.pkl"""
import sys,os,json,pickle,numpy as np; from scipy.io import wavfile; from scipy import signal
O='/mnt/project-files/ken-stevens-film/timing before and after/'; os.makedirs(O,exist_ok=True); TX=json.load(open('/root/prac/sentences.json')); KS=['d2','d7','E','H']
V=[('1 Before, rule table, slow',"/root/prac/r125.pkl"),('2 Rule table, 20 percent faster','/root/prac/r100.pkl'),("3 Natural voice's lengths",'/root/prac/vl.pkl'),("4 Controller's own timing",sys.argv[1])]
for n,f in V:
    R=pickle.load(open(f,'rb')); y=[]
    for k in KS: x=np.asarray(R[k]['y'],float); a=x[abs(x)>.02*abs(x).max()]; y+=[x/np.sqrt((a**2).mean())*.08,np.zeros(16000)]
    y=np.concatenate(y); y*=min(1,.95/abs(y).max()); wavfile.write(O+n+'.wav',16000,(y*32767).astype('int16')); print(n,round(len(y)/16000,1),'s, peak',round(abs(y).max(),2),[round(R[k]['seg'][-1][2]-R[k]['seg'][0][1],2) for k in KS])
print([TX[k] for k in KS])
