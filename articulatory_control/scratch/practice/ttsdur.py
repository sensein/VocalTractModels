"""Length of each sound in the TTS sentences, matched to our sound lists."""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x','none']
import pickle,numpy as np; from film.recognizer import align
MAP={'O':'oʊ','I':'aɪ','A':'eɪ','ɔ':'ɑ','ɑ':'ɑ','ɐ':'ə','ᵊ':'ə','ᵻ':'ɪ','T':'t','ɾ':'t','ɡ':'g','ɹ':'ɹ','ɜ':'ɚ','ʔ':'t'}
def sounds(q):
    """(sound, start, length); stress marks and spaces go to the sound after them."""
    d=q['d']; t=d[0]; o=[]; hold=0.
    for c,x in zip(q['ph'],d[1:-1]):
        if c in 'ˈˌ ː': hold+=x
        elif c in '.,;:!?': break
        else: o.append([MAP.get(c,c),t,hold+x]); t+=hold+x; hold=0.
    return o
def matched(q,words):
    """Lengths for our sounds (closure and release together), NaN where the voice says another sound."""
    ref=[p for w in words for p in w[0]]; s=sounds(q); m=[]; i=0; S=[x[0] for x in s]
    while i<len(s):          # ɜɹ and əɹ are one sound
        if s[i][0] in('ə','ɚ') and i+1<len(s) and s[i+1][0]=='ɹ': m.append(['ɚ',s[i][1],s[i][2]+s[i+1][2]]); i+=2
        else: m.append(s[i]); i+=1
    P=align(ref,[x[0] for x in m]); o=[]; j=0
    for a,b,_ in P:
        if a is not None: o.append(m[j][2] if b is not None and (a==b or (a in 'ʌəɪ' and b in 'ʌəɪ')) else np.nan)
        j+=b is not None
    return ref,np.array(o)
if __name__=='__main__':
    K=pickle.load(open('/root/tts/kk.pkl','rb')); import draw_v; A={}; n=0; tot=0; syl=[]
    for q in K:
        W=[(p,None,c) for w,p,c in q['words']] if 'words' in q else draw_v.words(q['text']); r,d=matched(q,W); n+=np.isnan(d).sum(); tot+=len(d); nv=sum(p in draw_v.VOW for p in r); s=sounds(q); syl.append(nv/(s[-1][1]+s[-1][2]-s[0][1])); [A.setdefault(p,[]).append(x) for p,x in zip(r,d) if x==x]
    print('unmatched',n,'of',tot,'syllables per second',np.mean(syl).round(2)); print({p:(int(1000*np.mean(v)),len(v)) for p,v in sorted(A.items(),key=lambda q:-np.mean(q[1]))})
