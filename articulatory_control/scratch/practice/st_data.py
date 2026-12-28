"""Film, model, and SPARC on one clock (sound time, 10 ms): traced contours (each frame alone, and smoothed), the model fitted to the film, and SPARC's reading of Ken's sound and of the model's sound."""
import sys; sys.path.insert(0,'/root/ac'); sys.argv=['x','none']; import pickle,csv,numpy as np; from scipy import signal; from scipy.io import wavfile; import film.say as SAY; from film.sentences import SEG
D='/root/ac/data/film/'; O_=np.array([223.,115.]); cm=lambda P:(np.asarray(P,float)-O_)*[1,-1]/28.; FPS=30.005; C0=np.array([.3,-.8]); ANG=np.radians(np.linspace(205,38,13)); U=np.c_[np.cos(ANG),np.sin(ANG)]
def rays(P):
    """Distance of the tongue's surface from a fixed point along 13 directions, and the foremost point."""
    a,b=P[:-1]-C0,P[1:]-P[:-1]; o=np.full(13,np.nan)
    for i,u in enumerate(U):
        den=b[:,0]*(-u[1])+b[:,1]*u[0]; 
        with np.errstate(all='ignore'): s=(-a[:,0]*(-u[1])-a[:,1]*u[0])/den; r=(a+s[:,None]*b)@u
        k=(s>=0)&(s<=1)&(r>0); o[i]=r[k].max() if k.any() else np.nan
    t=P[8:]; return np.r_[o,t[t[:,0].argmax()]]
def fillnan(X):
    for j in range(X.shape[1]): k=np.isnan(X[:,j]); X[k,j]=np.interp(np.flatnonzero(k),np.flatnonzero(~k),X[~k,j]) if k.any() else X[k,j]
    return X
TR=list(csv.DictReader(open('/mnt/project-files/ken-stevens-film/dataset/annotations/tracks.csv'))); fr=np.array([int(r['frame']) for r in TR]); g=lambda k:np.array([float(r[k]) if r[k] else np.nan for r in TR]); jl=np.stack([g(k) for k in ('mental_spine_x_cm','mental_spine_y_cm','lip_gap_cm','upper_lip_front_cm','lower_lip_front_cm')],1); jl=fillnan(jl)
z=np.load(D+'tongue_free_all.npz'); I=np.arange(len(z['raw'])); jl=np.stack([np.interp(I+48,fr,c) for c in jl.T],1); tp=(I+48)/FPS
raw=fillnan(np.stack([rays(cm(p)) for p in z['raw']])); smo=fillnan(np.stack([rays(cm(p)) for p in z['P']])); F1=dict(raw=np.c_[raw,jl],smooth=np.c_[smo,jl])
fs,a=wavfile.read(D+'a.wav'); a=a.astype(float); a=a if a.ndim==1 else a.mean(1); a=signal.resample_poly(a,16000,fs)
def where(x): c=signal.fftconvolve(a,np.asarray(x,float)[::-1],'valid'); return int(np.argmax(c))/16000
rs=lambda e,t0,t:np.stack([np.interp(t,t0+(np.arange(len(e))+.5)*.02,c) for c in e.T],1); OUT=[]; PT=pickle.load(open('/root/prac/points.pkl','rb')); FM={k:x for k,x,_ in pickle.load(open('/root/cw/filmwin.in','rb'))}
lab=pickle.load(open('/root/cw/film31.lab','rb')); X31={k[1]:x for k,x,_ in pickle.load(open('/root/cw/film31.in','rb')) if k[0]=='film'} if True else 0; IT=list(csv.DictReader(open('/mnt/project-files/ken-stevens-film/dataset/annotations/items.csv')))
S3=pickle.load(open('/root/sp/st3f.out','rb'))
for j,(k,c,_) in enumerate(pickle.load(open('/root/sp/filmwin.sp','rb'))):
    q=SAY.Q_[j]; T0=where(FM[k]); t=np.arange(q['t0']+.12,SEG[j][-1][2]+.02,.01); lag=np.array([float(q['lag'].at(x)) for x in t]) if hasattr(q['lag'],'at') else q['lag']; pic=t-lag; fe={}; r=dict(name=f'sentence {j+1}',t=t,ref=rs(c['ema'],T0,t),seg=SEG[j],loud=np.interp(t,T0+np.arange(len(c['loudness']))*.02,c['loudness'].ravel()))
    for n in F1: r[n]=np.stack([np.interp(pic,tp,v) for v in F1[n].T],1)
    for n in ('picown','v3'):
        p=PT[('film',(n,j))]; tm=float(p['t0'])+np.arange(len(p['P']))*.005; R=fillnan(np.stack([rays(x) for x in np.asarray(p['P'],float)])); r[n]=np.stack([np.interp(t,tm,v) for v in np.c_[R,p['j'],p['lips']].T],1); c3=S3[(n,j)]; t3=float(SAY.Q_[j]['t0']); r['heard '+n]=rs(c3['ema'],t3,t); fe[n]=dict(pitch=np.interp(t,t3+(np.arange(len(c3['pitch']))+.5)*.02,c3['pitch'].ravel()),per=np.interp(t,t3+(np.arange(len(c3['pitch']))+.5)*.02,c3['periodicity'].ravel()),loud=np.interp(t,t3+np.arange(len(c3['loudness']))*.02,c3['loudness'].ravel()))
    fe['film']=dict(pitch=np.interp(t,T0+(np.arange(len(c['pitch']))+.5)*.02,c['pitch'].ravel()),per=np.interp(t,T0+(np.arange(len(c['pitch']))+.5)*.02,c['periodicity'].ravel()),loud=r['loud']); r['fe']=fe; OUT.append(r)
for k,c,*_ in pickle.load(open('/root/sp/film31.sp','rb')):
    if k[1]>30: continue
    it=IT[k[1]]; assert it['item']==k[2],(it['item'],k); T0=where(X31[k[1]]); lag=float(it['sound_minus_picture_s']); t=np.arange(T0+.03,T0+len(c['ema'])*.02-.03,.01); r=dict(name=k[2],t=t,ref=rs(c['ema'],T0,t),loud=np.interp(t,T0+np.arange(len(c['loudness']))*.02,c['loudness'].ravel()),ev={a:float(b) for a,b in it.items() if a not in('item',) and b})
    for n in F1: r[n]=np.stack([np.interp(t-lag,tp,v) for v in F1[n].T],1)
    OUT.append(r)
pickle.dump(OUT,open('/root/prac/st.pkl','wb')); print(len(OUT),[len(r['t']) for r in OUT][:6],{k:np.shape(v) for k,v in OUT[0].items() if k!='seg'})
