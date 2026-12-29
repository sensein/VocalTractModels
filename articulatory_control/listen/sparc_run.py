"""Encode audio (list of key, x, 16000) with SPARC, and decode it again."""
import sys,pickle,warnings; warnings.filterwarnings('ignore'); import numpy as np, torch; torch.set_num_threads(4)
from sparc import load_model
import sparc.sparc as S
C='/mnt/project-files/sparc-weights/'; ck=torch.load(C+'model_english_1500k.ckpt',map_location='cpu',weights_only=True); print('loaded with weights only; keys',list(ck),list(ck['state_dict']))
m=load_model(config=C+'model_english_1500k.yaml',ckpt=C+'model_english_1500k.ckpt',device='cpu')
if __name__=='__main__':
    J=pickle.load(open(sys.argv[1],'rb')); O=[]
    for k,x,fs in J: c=m.encode(np.asarray(x,'float32')); y=m.decode(**c); O.append((k,{a:np.asarray(b) for a,b in c.items() if a in('ema','pitch','loudness','spk_emb','periodicity','pitch_stats')},y)); print(k,c['ema'].shape,len(y),flush=True)
    pickle.dump(O,open(sys.argv[2],'wb'))
