import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']; import pickle; from control.speak import *; import control.speak as CS; from texture import *
import numpy as np
src=open('/root/ac/vt/timedomain.py').read(); i=src.index('out[t'); print(src[i-200:i+500])
R=pickle.load(open('/root/prac/r100.pkl','rb'))['E']; P=pickle.load(open('/root/prac/rp.pkl','rb'))['E']; T=len(R['K']['z']); y,o=voice_it(R['K'],R['seg'],R['acc'],T,P['f0'],speaker(),rounds=3); print({k:np.shape(q) for k,q in o.items()}); print(R['seg']); pickle.dump((y,o,R['seg']),open('/root/prac/puls.pkl','wb'))
