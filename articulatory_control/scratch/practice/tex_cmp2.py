import sys; ARG_=sys.argv[1:]; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); from texture import *; from control.speak import finish; S={}
for f in ARG_:
    O=pickle.load(open(f'/root/prac/{f}.pkl','rb'))
    for n in dict.fromkeys(a for a,_,_ in O): S[n]=[(finish(r['raw'],True),16000) for a,k,r in O if a==n]
import os; LOWCUT=float(os.environ.get('LOWCUT','0'))
if LOWCUT:
    h=signal.firwin2(1025,[0,60/8000,110/8000,190/8000,1],10**(np.array([-LOWCUT-6,-LOWCUT,-LOWCUT,0,0])/20)); S={k+' low cut':[(signal.fftconvolve(y,h,'same'),fs) for y,fs in v] for k,v in S.items()}
head(); table(S)
