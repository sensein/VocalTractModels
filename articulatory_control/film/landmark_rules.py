"""Fixed acoustic rules, one per sound event, applied near a coarse mark. The rules and most of this code come from the scene analysis work in the same project. SET[0] is the standard setting; the others show how much a rule itself moves."""
import numpy as np
from scipy.signal import butter,sosfiltfilt
SR=16000
SET=[dict(w=3,fr=.5,th=9),dict(w=2,fr=.5,th=9),dict(w=5,fr=.5,th=9),dict(w=3,fr=.35,th=6),dict(w=3,fr=.65,th=12)]
BANDS=dict(low=(70,500),mid=(500,4000),f2=(900,4000),hi=(3000,7600),rel=(1500,7600))
class Snd:
    def __init__(s,x):
        s.x=x; s.b={k:sosfiltfilt(butter(4,v,'band',fs=SR,output='sos'),x) for k,v in BANDS.items()}; s.lp=sosfiltfilt(butter(4,[60,700],'band',fs=SR,output='sos'),x); s.e={}
    def env(s,b,w):
        """level in dB every 1/4 ms, centered window of w ms"""
        if (b,w) not in s.e:
            n=int(w*16); c=np.cumsum(np.r_[0,s.b[b]**2]); i=np.arange(0,len(s.x),4); a=np.clip(i-n//2,0,len(s.x)); z=np.clip(i+n//2,0,len(s.x)); s.e[b,w]=10*np.log10((c[z]-c[a])/np.maximum(z-a,1)+1e-10)
        return s.e[b,w]
def cross(L,t,lo,hi,fr,up):
    """time where level crosses fraction fr between the level before and the level after, nearest the largest change; None if the change is under 6 dB"""
    q=lambda a:int(round(a*4000)); a,b=max(q(t+lo),0),min(q(t+hi),len(L)); z=L[a:b]
    if len(z)<80: return None
    k=40; d=np.convolve(z,np.r_[np.ones(k)/k,-np.ones(k)/k],'valid')*(1 if up else -1)   # mean of next 10 ms minus mean of previous 10 ms
    j=d.argmax()+k; A=np.median(z[max(j-k*2,0):j-8] if j>16 else z[:8]); B=np.median(z[j+8:j+k*2] if len(z)-j>16 else z[-8:])
    if (B-A)*(1 if up else -1)<6: return None
    m=A+fr*(B-A); y=(z>=m) if up else (z<=m); r=np.arange(max(j-k,1),min(j+k,len(z))); c=r[(y[r])&(~y[r-1])]
    return None if len(c)==0 else (a+c[abs(c-j).argmin()])/4000
def release(S,t,p):
    L=S.env('rel',max(p['w']-1,1)); q=lambda a:int(round(a*4000)); a,b=max(q(t-.030),0),min(q(t+.030),len(L)); z=L[a:b]; 
    if len(z)<100: return None
    base=np.array([np.median(z[max(i-40,0):max(i-6,1)]) for i in range(len(z))]); r=z-base; i=np.where(r[20:]>p['th'])[0]+20
    if len(i)==0: return None
    g=np.split(i,np.where(np.diff(i)>12)[0]+1); return (a+g[int(np.argmax([r[k].max() for k in g]))][0])/4000      # first instant of the largest burst
def voicing(S,t,p):
    """first of three low-frequency cycles that repeat each other, at the upward zero crossing before its peak; None if voicing is already on at the start of the window"""
    pre,post=.045,.075; a=int((t-pre)*SR); b=int((t+post)*SR)
    if a<0 or b>len(S.lp): return None
    z=S.lp[a:b]; e=z**2; ref=np.sqrt(np.convolve(e,np.ones(160)/160,'same').max()); y=S.x[a:b]-S.x[a:b].mean()
    pk=np.where((z[1:-1]>z[:-2])&(z[1:-1]>=z[2:])&(z[1:-1]>.12*p['th']/9*ref))[0]+1; best=None
    for k in pk:
        n=np.arange(40,232); m=[]                                      # period 2.5 to 14.5 ms
        if k+3*232>len(z): break
        q=z[k-8 if k>8 else 0:]; c=np.array([np.dot(q[:2*d],q[d:3*d])/np.sqrt(np.dot(q[:2*d],q[:2*d])*np.dot(q[d:3*d],q[d:3*d])+1e-12) for d in n[::2]]); r=c.max(); d=n[::2][c.argmax()]
        hf=np.sqrt(np.mean(S.b['hi'][a+k:a+k+d]**2)); lf=np.sqrt(np.mean(z[k:k+d]**2))
        if r>.75+.1*(p['fr']-.5) and lf>hf*p['w']/3: best=k; break
    if best is None: return None
    i=best
    while i>0 and z[i]>0: i-=1
    return None if i<48 else (a+i)/SR
RULE = {'closure': lambda S, t, p: cross(S.env('f2', p['w']), t, -.045, .045, p['fr'], False), 'release': release, 'constriction': lambda S, t, p: cross(S.env('hi', p['w'] + 2), t, -.045, .045, p['fr'], True), 'voicing onset': voicing,
        'nasal closure': lambda S, t, p: cross(S.env('f2', p['w'] + 2), t, -.045, .045, p['fr'], False), 'nasal release': lambda S, t, p: cross(S.env('f2', p['w'] + 2), t, -.045, .045, p['fr'], True)}
