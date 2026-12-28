import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); from texture import *; from control.speak import finish; from scipy.io import wavfile
import glob; W=sorted(glob.glob('/root/timit/d/timit/*-m*/s[ix]*.wav')); S={}
def rd(f): 
    fs,y=wavfile.read(f); return y.astype(float),fs
S['people, 8 men']=[rd(f) for f in W[::3]]; KK=pickle.load(open('/root/tts/kk.pkl','rb'))[220:]; S['Kokoro']=[(q['y'],24000) for q in KK if q['key'] in ('d2','d7','E','H')]; S['film']=[(x,fs) for _,x,fs in pickle.load(open('/root/cw/filmwin.in','rb'))]; PT=pickle.load(open('/root/prac/pt.pkl','rb')); S['4 pattern, SPARC']=[(PT[k]['y'],16000) for k in ('d2','d7','E','H')]
O=pickle.load(open('/root/prac/tex.pkl','rb'))
S['base']=[(finish(r['raw'],True),16000) for a,k,r in O if a=='base']

table(S)
