import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
from film.recognizer2 import FIX; from film.recognizer import right_words,re; import pickle,json,zlib,base64,numpy as np
from swap import TX
Z=json.loads(zlib.decompress(base64.b85decode(open('/root/blind/key.bin','rb').read()))); K=json.loads(Z['k'])['test']; O=dict(pickle.load(open('/root/cw/prac.out','rb')))
def nz(t): w=[]; [w.extend(FIX.get(u,u).split()) for u in re.sub(r"[^a-z0-9' ]",' ',t.lower()).split()]; return w
H=[nz(O[('model',l)]) for l in 'ABCDEFGH']; M=np.array([[right_words([w for w,_,_ in K[j]],h,[c for _,_,c in K[j]]) for j in range(8)] for h in H]); T=np.array([[right_words([w for w,_,_ in K[j]],h) for j in range(8)] for h in H]); off=~np.eye(8,dtype=bool); print('CrisperWhisper turbo on A to H: content',np.trace(M),'of',sum(c for s in K for _,_,c in s),'chance',(M[off].sum()/7).round(1),'all',np.trace(T),'of',sum(map(len,K)),'chance',(T[off].sum()/7).round(1),np.diag(M))
