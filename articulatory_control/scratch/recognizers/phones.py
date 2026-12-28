"""Usage: phones.py in.pkl out.pkl model(pasketti|adult). Greedy CTC phone strings, and log probabilities per frame (20 ms)."""
import sys,pickle,time,json,warnings; warnings.filterwarnings('ignore'); import numpy as np, torch
from huggingface_hub import hf_hub_download as get
from transformers import WavLMForCTC, Wav2Vec2ForCTC
J=pickle.load(open(sys.argv[1],'rb')); R={'pasketti':'drivendata/pasketti-phonetic','adult':'facebook/wav2vec2-lv-60-espeak-cv-ft'}[sys.argv[3]]; M=(WavLMForCTC if 'pasketti' in R else Wav2Vec2ForCTC).from_pretrained(R).eval(); V={i:s for s,i in json.load(open(get(R,'vocab.json'))).items()}; pp=json.load(open(get(R,'preprocessor_config.json'))); print(pp); blank=M.config.pad_token_id; t=time.time(); O=[]
for k,x,fs in J:
    assert fs==16000; x=np.asarray(x,'float32'); x=np.r_[np.zeros(3200,'float32'),x,np.zeros(3200,'float32')]
    if pp.get('do_normalize',True): x=(x-x.mean())/np.sqrt(x.var()+1e-7)
    with torch.no_grad(): L=torch.log_softmax(M(torch.tensor(x)[None].float()).logits[0],-1).numpy()
    a=L.argmax(1); s=[V[i] for n,i in enumerate(a) if i!=blank and (n==0 or a[n-1]!=i)]; O.append((k,s,L.astype('float16')))
pickle.dump(dict(out=O,vocab=V,blank=blank),open(sys.argv[2],'wb')); print('s per item',(time.time()-t)/len(J))
