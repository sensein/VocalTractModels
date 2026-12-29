"""Movements made by the masked network, played by SPARC in Ken's voice."""
import sys; ARG=sys.argv[1:]; sys.argv=['x']; exec(open('/root/sp/natdec.py').read().split("F=pickle.load")[0]); torch.set_num_threads(4)
from collections import defaultdict
def play(mv):          # 100 per second -> 50; channels around the sentence's mean, pitch in 3 semitones, loudness log10
    x=mv[:len(mv)//2*2].reshape(-1,2,14).mean(1); f=108.*2**(x[:,12]*3/12); return np.asarray(m.decode((x[:,:12]+nat).astype('float32'),f[:,None].astype('float32'),((10**x[:,13]-1e-3).clip(0)*q95)[:,None].astype('float32'),spk),float)
for src in ARG:
    W=defaultdict(dict); C=pickle.load(open(f'/root/prac/{src}.pkl','rb')); C.pop('lengths',None)
    for (kind,s,k),c in C.items(): W[(kind,s)][k]=dict(y=play(c['m']),seg=[('x',float(a),float(b)) for a,b in zip(c['ed'][:-1],c['ed'][1:])])
    for (kind,s),r in W.items(): pickle.dump(r,open(f'/root/prac/{src}_{kind}{s}.pkl','wb')); print(src,kind,s,len(r))
