"""The natural voices' random sentences as items for masked/net.py; practice sentences apart."""
import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); sys.argv=['x']; import pickle,glob,os,numpy as np,re; import gennet3 as G; from masked import data; from scipy import signal
def one(a):
    q,c=a; w,d,t0=G.lengths(q); ok=~np.isnan(d); d=np.where(ok,d,.06); ed=t0+np.r_[0,np.cumsum(d)]; y=signal.resample_poly(np.asarray(q['y'],float),2,3); o=data.item(w,ed,y,np.asarray(c['ema']),np.asarray(c['loudness']),spk=np.eye(2)[int(q['voice']=='am_fenrir')],name=q.get('key')); o['ok']=ok; o['v']=q['voice']; return o
if __name__=='__main__':
    from multiprocessing import get_context
    AU={}; 
    for a in range(3): AU.update({n:y for n,y,_,_ in pickle.load(open(f'/root/tts/audio_{a}.pkl','rb'))})
    E={k:c for f in ('/root/sp/ran.out','/root/sp/nat.out','/root/sp/more.out') for k,c in pickle.load(open(f,'rb'))}; J=[]
    for i,q in enumerate(G.KK):
        k=(q['voice'],q['key']) if 'key' in q else ('ran',i)
        if k in E and (q.get('y') is not None or i in AU): J.append((dict(q,y=q['y'] if q.get('y') is not None else AU[i]),E[k]))
    for f in sorted(glob.glob('/root/tts/more_[0-9].pkl')):
        for i,q in enumerate(pickle.load(open(f,'rb'))):
            if ('more',f[-5],i) in E: J.append((q,E[('more',f[-5],i)]))
    with get_context('spawn').Pool(4) as p: D=p.map(one,J,chunksize=8)
    D=[q for q in D if np.isfinite(q['m']).all()]; os.makedirs('/root/prac/shards',exist_ok=True); tr=[q for q in D if q['name'] is None]; pickle.dump([q for q in D if q['name']],open('/root/prac/shard_test.pkl','wb')); n=len(tr)//3+1; [pickle.dump(tr[i*n:i*n+n],open(f'/root/prac/shards/{i:04d}.pkl','wb')) for i in range(3)]; print(len(tr),'sentences',round(sum(len(q['m']) for q in tr)/6000,1),'minutes; practice',len(D)-len(tr))
