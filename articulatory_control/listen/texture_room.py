import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); from texture import *; from control.speak import finish
def room(y,rt=.25,drr=10,seed=1,fs=16000):
    """A small quiet room: the direct sound, then a decaying tail starting 3 ms later (assumed)."""
    n=int(rt*fs); r=np.random.default_rng(seed).normal(size=n)*10**(-3*np.arange(n)/n); r[:48]=0; r*=np.sqrt(10**(-drr/10)/(r**2).sum()); r[0]=1; return signal.fftconvolve(y,r)[:len(y)]
def cut(y,g=9): h=signal.firwin2(2049,[0,60/8000,130/8000,210/8000,1],10**(np.array([-g-4,-g,-g,0,0])/20)); return signal.fftconvolve(y,h,'same')
if __name__=='__main__':
    B={k:finish(r['raw'],True) for n,k,r in pickle.load(open('/root/prac/tex6.pkl','rb')) if n.startswith('ps .65 asp')}
    S={'dry':B.values(),'low cut':[cut(y) for y in B.values()]}
    for rt,d in ((.15,15),(.25,10),(.25,5)): S[f'room {rt} {d}']=[room(y,rt,d) for y in B.values()]
    S['cut + room .25 10']=[room(cut(y),.25,10) for y in B.values()]
    table({k:[(y,16000) for y in v] for k,v in S.items()})
