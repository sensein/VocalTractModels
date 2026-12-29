"""Usage: cw.py in.pkl out.pkl [model]. in: list of (key, float32 audio, rate). Verbatim English, no hints."""
import sys,pickle,time,warnings; warnings.filterwarnings('ignore'); import numpy as np
from crisperwhisper import CrisperWhisperModel
J=pickle.load(open(sys.argv[1],'rb')); m=CrisperWhisperModel(sys.argv[3] if len(sys.argv)>3 else 'turbo',device='cpu',compute_type='int8'); t=time.time(); O=[]
for k,x,fs in J: r=m.transcribe(np.asarray(x,'float32'),sr=fs,language='en',mode='verbatim',temperature_fallback=False); O.append((k,r.text))
pickle.dump(O,open(sys.argv[2],'wb')); print('seconds per item',(time.time()-t)/max(len(J),1),getattr(m,'backend',''))
