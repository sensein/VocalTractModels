"""The joint pattern: from the sounds of a sentence, their neighbors, stress, and places in the word to the lengths and to the movements (SPARC's channels) together. Learned on the natural voice's random sentences, tested on the practice sentences, which are left out."""
import sys,os; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']; import pickle,json,numpy as np,torch,ttsdur,draw_v; torch.set_num_threads(3)
KK=pickle.load(open('/root/tts/kk.pkl','rb')); E={k:c for f in ('/root/sp/ran.out','/root/sp/nat.out') if os.path.exists(f) for k,c in pickle.load(open(f,'rb'))}; TX=json.load(open('/root/prac/sentences.json')); V=set('i ɪ ɛ æ ɑ ʌ ʊ u aɪ oʊ ə ɚ eɪ'.split()); PH=['#']+sorted(set('i ɪ ɛ æ ɑ ʌ ʊ u aɪ oʊ ə ɚ p t k b d g s z ʃ f v ð n m ŋ l w j h ɹ eɪ θ'.split())); IX={p:i for i,p in enumerate(PH)}; M=10
START={'h':.026,'ʃ':.064,'w':.050,'ð':.036,'j':.048,'aɪ':.031,'p':.030}
def sounds_of(words):
    """One row for each sound: phone, stress, content word, first or last in the word, last word, after the vowel."""
    o=[]
    for wi,(ph,st,c) in enumerate(words):
        nv=[k for k,p in enumerate(ph) if p in V]
        for k,p in enumerate(ph): o.append((p,[k==st,bool(c),k==0,k==len(ph)-1,wi==len(words)-1,bool(nv) and k>nv[-1],wi==0,len(ph)<=2]))
    return o
def feats(words):
    s=sounds_of(words); n=len(s); X=np.zeros((n,5*len(PH)+3*8))
    for i in range(n):
        for a,j in enumerate(range(i-2,i+3)): X[i,a*len(PH)+(IX.get(s[j][0],0) if 0<=j<n else 0)]=1
        for a,j in enumerate(range(i-1,i+2)): X[i,5*len(PH)+a*8:5*len(PH)+a*8+8]=s[j][1] if 0<=j<n else 0
    return X.astype('float32')
def wordsof(q): return draw_v.words(q['text']) if 'key' in q else [(p,next((j for j,x in enumerate(p) if x in V and x!='ə' and not(w=='beside' and x=='i')),None),c) for w,p,c in q['words']]
def lengths(q):
    w=wordsof(q); r,d=ttsdur.matched(q,w); d=d.copy(); s=ttsdur.sounds(q); f=START.get(s[0][0],.037); d[0]+=f; d[-1]=max(d[-1]-.305,.05); return w,d,s[0][1]-f
class Net(torch.nn.Module):
    """A shared code for each stretch of sounds; one head for the length, one for the movement inside the sound (M moments, 12 channels), which also sees the lengths of the sound and its neighbors."""
    def __init__(s,d): super().__init__(); s.a=torch.nn.Sequential(torch.nn.Linear(d,128),torch.nn.GELU(),torch.nn.Dropout(.25),torch.nn.Linear(128,96),torch.nn.GELU()); s.d=torch.nn.Linear(96,1); s.m=torch.nn.Sequential(torch.nn.Linear(96+3,192),torch.nn.GELU(),torch.nn.Dropout(.2),torch.nn.Linear(192,M*14)); s.k=torch.nn.Linear(d,1)
    def forward(s,x,l): c=s.a(x); return (s.d(c)+s.k(x))[:,0],s.m(torch.cat([c,l],1)).reshape(-1,M,14)
def ctxlen(d): l=np.log(np.maximum(d,.02)); m=l.mean(); q=np.r_[m,l,m]; return np.stack([q[:-2],q[1:-1],q[2:]],1).astype('float32')+2.6
def moments(e,ed): t=np.concatenate([a+(np.arange(M)+.5)/M*(b-a) for a,b in zip(ed[:-1],ed[1:])]); T=(np.arange(len(e))+.5)*.02; return np.stack([np.interp(t,T,c) for c in e.T],1).reshape(-1,M,12)
def contour(y,fs,ed):
    """Pitch in semitones around the sentence's median, joined across the voiceless parts, at the moments of each sound."""
    from f0 import f0; f=f0(y,fs); t=.0225+np.arange(len(f))*.01; ok=~np.isnan(f)&(t>ed[0])&(t<ed[-1]); st=12*np.log2(f[ok]/np.median(f[ok])); st=np.clip(st,-9,12); from scipy.signal import medfilt; st=medfilt(st,5); u=np.concatenate([a+(np.arange(M)+.5)/M*(b-a) for a,b in zip(ed[:-1],ed[1:])]); return np.interp(u,t[ok],st).reshape(-1,M,1)
AU={}
def data():
    D=[]
    for a in range(3): AU.update({n:y for n,y,_,_ in pickle.load(open(f'/root/tts/audio_{a}.pkl','rb'))})
    for i,q in enumerate(KK):
        k=(q['voice'],q['key']) if 'key' in q else ('ran',i)
        if k not in E: continue
        w,d,t0=lengths(q); ok=~np.isnan(d); d=np.where(ok,d,.06); ed=t0+np.r_[0,np.cumsum(d)]; e=E[k]['ema']; mv=moments(e,ed); mv=mv-mv.reshape(-1,12).mean(0); mv=np.concatenate([mv,contour(q['y'] if q.get('y') is not None else AU[i],24000,ed)/3.,np.maximum(moments((lambda l:np.log10(l/np.percentile(l,95)+1e-3))(E[k]['loudness'])[:,None].repeat(12,1),ed)[:,:,:1],-2.5)],2); D.append(dict(key=q.get('key'),v=q['voice'],w=w,x=feats(w),d=d,ok=ok,mv=mv.astype('float32')))
    return D
def train(D,seeds=3,ep=60):
    X=torch.tensor(np.concatenate([q['x'] for q in D])); Yd=torch.tensor(np.concatenate([np.log(q['d']) for q in D]).astype('float32')); L=torch.tensor(np.concatenate([ctxlen(q['d']) for q in D])); Ym=torch.tensor(np.concatenate([q['mv'] for q in D])); ok=torch.tensor(np.concatenate([q['ok'] for q in D]).astype('float32')); N=[]
    for sd in range(seeds):
        torch.manual_seed(sd); n=Net(X.shape[1]); op=torch.optim.AdamW(n.parameters(),2e-3,weight_decay=.05); sch=torch.optim.lr_scheduler.OneCycleLR(op,4e-3,total_steps=ep*(len(X)//64))
        for e in range(ep):
            pm=torch.randperm(len(X))
            for b in range(len(X)//64): i=pm[b*64:b*64+64]; a,m=n(X[i],L[i]+.05*torch.randn_like(L[i])); l=((a-Yd[i])**2*ok[i]).mean()*4+(((m-Ym[i])**2).mean((1,2))*ok[i]).mean(); op.zero_grad(); l.backward(); op.step(); sch.step()
        n.eval(); N.append(n)
    return N
def make(N,words,gain=1.,weak=1.7,d=None):
    """Lengths and movements for a new sentence. gain: pace (1 = the voice's own); words without content take weak times the change, as in people."""
    x=torch.tensor(feats(words))
    with torch.no_grad():
        if d is None: s=sounds_of(words); d=np.exp(np.mean([n(x,torch.zeros(len(x),3))[0].numpy() for n in N],0)); d=d*gain**np.array([1. if q[1][1] else weak for q in s])
        m=np.mean([n(x,torch.tensor(ctxlen(d/gain)))[1].numpy() for n in N],0)
    return d,m
if __name__=='__main__':
    D=data(); tr=[q for q in D if q['key'] is None]; te=[q for q in D if q['key']]; print('learned on',len(tr),'tested on',len(te)); N=train(tr); torch.save([n.state_dict() for n in N],'/root/prac/gennet3.pt'); a=[];b=[];ma=[];mb=[];mo=[]
    T={(q['v'],q['key']):q for q in te}
    for q in te: d,m=make(N,q['w']); i=q['ok'].copy(); i[[0,-1]]=False; a.append(np.log(d[i])); b.append(np.log(q['d'][i])); d,m=make(N,q['w'],d=q['d']); ma.append(m[:-1].reshape(-1,14)); mb.append(q['mv'][:-1].reshape(-1,14)); o=T[('am_fenrir' if q['v']=='am_michael' else 'am_michael',q['key'])]; mo.append(o['mv'][:-1].reshape(-1,14))
    a,b,ma,mb,mo=map(np.concatenate,(a,b,ma,mb,mo)); print('lengths, practice sentences: r %.2f rms %.2f explained %.0f%%'%(np.corrcoef(a,b)[0,1],np.sqrt(((a-b)**2).mean()),100*(1-((a-b)**2).mean()/b.var()))); c=lambda x:np.mean([np.corrcoef(x[:,j],mb[:,j])[0,1] for j in range(12)]); print('movements: made against the voice %.2f, the other voice %.2f, size %.2f'%(c(ma),c(mo),(ma.std(0)/mb.std(0)).mean())); print('pitch: r with the voice %.2f, the other voice %.2f; range 10 to 90%% %.1f, voice %.1f semitones'%(np.corrcoef(ma[:,12],mb[:,12])[0,1],np.corrcoef(mo[:,12],mb[:,12])[0,1],3*np.subtract(*np.percentile(ma[:,12],[90,10])),3*np.subtract(*np.percentile(mb[:,12],[90,10])))); print('loudness r %.2f, other voice %.2f'%(np.corrcoef(ma[:,13],mb[:,13])[0,1],np.corrcoef(mo[:,13],mb[:,13])[0,1]))
