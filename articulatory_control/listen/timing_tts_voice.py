import warnings; warnings.filterwarnings('ignore'); import sys,pickle,random,json,zlib,base64; sys.path.insert(0,'/root/blind'); import draw; from kokoro import KPipeline
K=json.loads(json.loads(zlib.decompress(base64.b85decode(open('/root/blind/key.bin','rb').read())))['k']); no={' '.join(w for w,_,_ in x) for x in K['reserve']}; P={k:v for k,v in json.load(open('/root/prac/sentences.json')).items()}; S=[]; rng=random.Random(77)
while len(S)<220:
    x=draw.draw(1,rng)[0][0]; t=' '.join(w for w,_,_ in x)
    if t not in no: S.append(x)
pl=KPipeline(lang_code='a',repo_id='hexgrad/Kokoro-82M'); O=[]
import torch; torch.set_num_threads(1)
def say(t,v):
    for r in pl(t[0].upper()+t[1:]+'.',voice=v): return r.phonemes,r.pred_dur.numpy()*.025,r.audio.numpy()
for n,x in enumerate(S): v=['am_michael','am_fenrir'][n%2]; ph,d,a=say(' '.join(w for w,_,_ in x),v); O.append(dict(words=x,ph=ph,d=d,voice=v,y=a if n<60 else None))
for k,t in P.items():
    for v in ('am_michael','am_fenrir'): ph,d,a=say(t,v); O.append(dict(key=k,text=t,ph=ph,d=d,voice=v,y=a))
pickle.dump(O,open('/root/tts/kk.pkl','wb')); print(len(O),O[3]['ph'])
