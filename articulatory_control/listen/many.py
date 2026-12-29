"""Many random word strings said by the model, for comparing its points with SPARC's channels. many.py N"""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/blind'); NN=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 0; sys.argv=['x','none']
from control.speak import *; import draw,random,json,zlib,base64,os; from vt import timedomain as td
LAST={}; _s=td.synth
def rec(A,L,ps,ct,ga,vel,an=None,ta=.2,lc=.6,**k): LAST.clear(); LAST.update(A=np.array(A,'f4'),Lx=np.array(L,'f4'),ps=np.array(ps),ct=np.array(ct),ga=np.array(ga),vel=np.array(vel)); return _s(A,L,ps,ct,ga,vel,an,ta,lc,**k)
td.synth=rec; ST={}
def job(s):
    f=f'/root/prac/gen/{s}.pkl'
    if os.path.exists(f): return s
    if not ST: T_,_=learn(); K_=json.loads(json.loads(zlib.decompress(base64.b85decode(open('/root/blind/key.bin','rb').read())))['k']); ST.update(T=T_,U=commands0(T_),g=speaker(),no={tuple(w for w,_,_ in x) for x in K_['test']+K_['reserve']}|{tuple(v.split()) for v in json.load(open('/root/prac/sentences.json')).values()})
    rng=random.Random(1000+s); i=0
    while True:
        S=draw.draw(1,rng)[0][0]
        if s%3==0: rng.shuffle(S); S=S[:6]          # word strings without grammar, for other neighbors
        if tuple(w for w,_,_ in S) not in ST['no']: break
    W=[(p,next((j for j,x in enumerate(p) if x in VOW and x!='ə'),None),c) for w,p,c in S]; seg,acc=timing(W,rate=rng.uniform(.95,1.4)); T=int(np.ceil((seg[-1][2]+.25)/DT/50)*50); top=rng.uniform(110,140); f0=pitch(seg,acc,T,top,top*.74); K=practice(seg,T,ST['T'],ST['U'],ST['g'],n=120); y,o=voice_it(K,seg,acc,T,f0,ST['g'],rounds=2)
    pickle.dump(dict(LAST,z=K['z'].astype('f4'),j=K['j'].astype('f4'),lips=K['lips'],lh=K['lh'],y=finish(y).astype('f4'),f0=f0,seg=seg),open(f,'wb')); return s
if __name__=='__main__':
    from multiprocessing import get_context
    with get_context('spawn').Pool(4,maxtasksperchild=40) as p:
        for n,s in enumerate(p.imap_unordered(job,range(NN),chunksize=1)):
            if n%20==0: print(n,flush=True)
    print('all')
