import sys; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0]); cut=pickle.load(open('/root/sp/own.cut','rb')); O={}
for k,x,fs in pickle.load(open('/root/sp/own.in','rb')):
    c=m.encode(x); O[k]={a:np.asarray(c[a]) for a in ('ema','pitch','loudness','spk_emb')}; O[k]['y']=np.asarray(m.decode(**c),float)
pickle.dump(O,open('/root/sp/own.out','wb'))
from scipy.io import wavfile; y=[]
for k in ('d2','d7','E','H'):
    a,b=cut[k]; x=O[k]['y'][int(a*16000):int(b*16000)]; v=x[abs(x)>.02*abs(x).max()]; y+=[x/np.sqrt((v**2).mean())*.08,np.zeros(16000)]
y=np.concatenate(y); y*=min(1,.95/abs(y).max()); wavfile.write('/mnt/project-files/ken-stevens-film/masked prediction/0b Original through SPARC in its own voice.wav',16000,(y*32767).astype('int16')); print(len(y)/16000)
