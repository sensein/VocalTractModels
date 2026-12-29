"""Side views at key moments, movements over time, and a slow loop of one /g/: the film's single frames, the fit with and without smoothing, and SPARC's six points. SPARC gives each channel in units of its own spread, for the one speaker it learned from; the places where its points rest are not given, so they are drawn at assumed resting places."""
import sys; sys.path[:0]=['/root/ac/listen','/root/ac']; import io,contextlib,os
with contextlib.redirect_stdout(io.StringIO()): from film_smoothness import *
sys.argv=['x','none']; import film.say as SAY, film.outline as OL; from film.sentences import SEG; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
FILM,SM,UN,KEN,OUR,INK,MUT,GRID='#00a37a','#666666','#f47230','#257de0','#f47230','#191919','#666666','#e4e4e0'; O_=np.array([223.,115.]); cm=lambda P:(np.asarray(P,float)-O_)*[1,-1]/28.; FPS=30.005; OUT='/mnt/project-files/ken-stevens-film/visual comparison/'; os.makedirs(OUT,exist_ok=True); plt.rcParams.update({'font.size':13,'text.color':INK,'axes.labelcolor':MUT,'xtick.color':MUT,'ytick.color':MUT,'axes.edgecolor':GRID})
ZF=np.load('/root/ac/data/film/tongue_free_all.npz'); RAWF=ZF['raw']; H=pickle.load(open('/root/sp/roughf.out','rb')); FIT={}
for i in (0,1):
    import film.shared_tongue as ST, jax; a=pickle.load(open(f'/root/ac/data/film/fitsound_picown_{i}.pkl','rb')); b=pickle.load(open(f'/root/prac/rough_fit_{i}_0_1.pkl','rb'))['fit']; Pa=np.array(jax.vmap(ST.surface)(ST.f4(a['z']))); FIT[i]=dict(t=a['case']['t0']+np.arange(len(Pa))*SAY.DT if hasattr(SAY,'DT') else a['case']['t0']+np.arange(len(Pa))*.005,smoothed=Pa,unsmoothed=np.asarray(b['P'],float))
lag=lambda i,t:float(SAY.Q_[i]['lag'].at(t)); frame=lambda i,t:int(round((t-lag(i,t))*FPS))-48; at=lambda i,k,t:FIT[i][k][int(np.argmin(abs(FIT[i]['t']-t)))]; T3=lambda i:float(SAY.Q_[i]['t0'])
def ken_ema(i): return R[i]['t'],R[i]['ref']
def our_ema(i,n='unsmoothed fit'): e=H[(n,i)]['ema']; return T3(i)+(np.arange(len(e))+.5)*.02,e
def three(P,top):
    """Points on the upper surface 0.8, 2.5, and 4.2 cm behind the foremost point, along the line."""
    Q=np.asarray(P)[:top]; j=8+int(Q[8:,0].argmax()); Q=Q[:j+1][::-1]; s=np.r_[0,np.cumsum(np.hypot(*np.diff(Q,axis=0).T))]; return np.array([[np.interp(d,s,Q[:,k]) for k in (0,1)] for d in (.8,2.5,4.2)])
# SPARC's front-back direction, checked against the film
X=np.concatenate([np.stack([np.ravel(three(cm(RAWF[frame(i,t)]),40)) for t in R[i]['t']]) for i in (0,1)]); Y=np.concatenate([R[i]['ref'] for i in (0,1)]); SGN=np.sign([np.corrcoef(X[:,4],Y[:,0])[0,1],np.corrcoef(X[:,2],Y[:,2])[0,1],np.corrcoef(X[:,0],Y[:,4])[0,1]]); print('front-back sign, r',[round(np.corrcoef(X[:,2*(2-j)],Y[:,2*j])[0,1],2) for j in range(3)],'height r',[round(np.corrcoef(X[:,2*(2-j)+1],Y[:,2*j+1])[0,1],2) for j in range(3)],'spread of channels',Y.std(0).round(1),'means',Y.mean(0).round(1))
sx=float(np.sign(SGN.sum())); REST=dict(TD=(-1.9,.9),TB=(0.2,.9),TT=(2.1,.2),LI=(3.1,-.7),UL=(4.4,.9),LL=(4.3,-1.1)); IDX=dict(TD=0,TB=2,TT=4,LI=6,UL=8,LL=10); GAIN=.4
def sparc(ax,e,col,ghost=None):
    f=lambda e:{n:np.array(REST[n])+GAIN*np.array([sx*e[IDX[n]],e[IDX[n]+1]]) for n in REST}; p=f(e); z=f(np.zeros(12)); [ax.plot(*z[n],'o',ms=6,mfc='w',mec='#b5b5b5',mew=1.3) for n in z]; q=np.array([p['TD'],p['TB'],p['TT']]); ax.plot(*q.T,color=col,lw=1.2,alpha=.6)
    for n in p: ax.plot([z[n][0],p[n][0]],[z[n][1],p[n][1]],color=col,lw=.8,alpha=.35); ax.plot(*p[n],'o',ms=9,color=col)
    ax.set_xlim(-4.6,5.6); ax.set_ylim(-6.2,4.4); ax.set_aspect('equal'); ax.axis('off')
def tract(ax,i,t,kind):
    k=frame(i,t); [ax.plot(*cm(P).T,color='#a9a9a9',lw=1.5) for n,P,_ in OL.parts(k) if not n.startswith(('Tongue','Glottis'))]; n=24+int(RAWF[k][24:40,0].argmax())+1; F=cm(RAWF[k][:n]); 
    if kind=='film': ax.plot(*F.T,color=FILM,lw=3.2)
    else: ax.plot(*F.T,color=FILM,lw=1.6,alpha=.75); P=at(i,kind,t); ax.plot(*P[:ST.NT].T,color=SM if kind=='smoothed' else UN,lw=3.2)
    ax.set_xlim(-4.6,5.6); ax.set_ylim(-6.2,4.4); ax.set_aspect('equal'); ax.axis('off')
seg=lambda i,w:SEG[i][w]; find=lambda i,p,n=0:[s for s in SEG[i] if s[0]==p][n]
W=[(0,'g','/g/ in “soggy”'),(0,'k','/k/ in “deck”',-1),(0,'d','/d/ in “did”'),(0,'s','/s/ in “set”'),(0,'ɑ','/ɑ/ in “soggy”'),(0,'i','/i/ in “soggy”')]; COL=['Film,\nsingle frame','Our fit,\nsmoothed','Our fit,\nno smoothing',"SPARC, from\nKen's sound",'SPARC, from\nour sound']
def grid(rows,name,title):
    fig,ax=plt.subplots(len(rows),5,figsize=(12.5,3.05*len(rows)+1.7),facecolor='w'); fig.subplots_adjust(left=.02,right=.995,top=1-1.5/(3.05*len(rows)+1.7),bottom=.09 if len(rows)>2 else .1,wspace=.02,hspace=.14)
    for r,(i,p,lb,*n) in enumerate(rows):
        s=find(i,p,n[0] if n else 0); t=.5*(s[1]+s[2]); print(lb,'time',round(t,3),'frame',frame(i,t))
        for c,kd in enumerate(('film','smoothed','unsmoothed')): tract(ax[r,c],i,t,kd)
        for c,(tt,e),col in ((3,ken_ema(i),KEN),(4,our_ema(i),OUR)): sparc(ax[r,c],np.array([np.interp(t,tt,x) for x in e.T]),col)
        ax[r,0].text(.0,1.0,lb,transform=ax[r,0].transAxes,fontsize=15,va='bottom',weight='bold')
        if r==0: [ax[0,c].text(.5,1.17,COL[c],transform=ax[0,c].transAxes,ha='center',va='bottom',fontsize=14) for c in range(5)]
    fig.suptitle(title,x=.02,ha='left',fontsize=17,y=.993); fig.text(.02,.012,"Thin green line: the film's trace. Gray: palate, velum, throat wall, and lips from the film. SPARC's points are another\nspeaker's, in units of their own spread; open circles are resting places that I assumed, and it gives no palate.",fontsize=12,color=MUT); fig.savefig(OUT+name,dpi=110); plt.close(fig)
grid(W[:3],'Tract at closures.png','Tongue at three closures'); grid(W[3:],'Tract in s and vowels.png','Tongue in /s/ and two vowels')
TT=['Why did Ken set the soggy net on top of his deck?','I have put blood on her two clean yellow shoes.']; lipk=17
for i in (0,1):
    t=R[i]['t']; ks=[frame(i,x) for x in t]; kf=np.unique(ks); tf=np.array([(k+48)/FPS for k in kf]); tf=np.array([x+lag(i,x) for x in tf]); FR=np.stack([three(cm(RAWF[k]),40) for k in kf]); A={n:np.stack([three(P,ST.NT) for P in FIT[i][n]]) for n in ('smoothed','unsmoothed')}; te,E=ken_ema(i); to,Eo=our_ema(i); x0=t[0]
    for nm,rows in (('height',[('Tip height',0,1,5,1),('Blade height',1,1,3,1),('Back height',2,1,1,1),('Lip opening',None,None,None,1)]),('front-back',[('Tip, front up',0,0,4,sx),('Blade, front up',1,0,2,sx),('Back, front up',2,0,0,sx)])):
        fig,ax=plt.subplots(2*len(rows),1,figsize=(12.5,2.05*2*len(rows)+1.5),sharex=True,facecolor='w'); hh=2.05*2*len(rows)+1.5; fig.subplots_adjust(left=.13,right=.99,top=1-1.45/hh,bottom=.6/hh,hspace=.13)
        for r,(lb,pt,d,ch,sg) in enumerate(rows):
            a,b=ax[2*r],ax[2*r+1]
            if pt is None: a.plot(tf-x0,np.interp(tf,t,R[i]['raw'][:,lipk]),'o-',ms=4,lw=1.2,color=FILM); lip=lambda e:e[:,9]-e[:,11]; b.plot(te-x0,lip(E),color=KEN,lw=2.2); b.plot(to-x0,lip(Eo),color=OUR,lw=2,ls=(0,(4,1.5)))
            else: a.plot(tf-x0,FR[:,pt,d],'o',ms=5,color=FILM); a.plot(FIT[i]['t']-x0,A['smoothed'][:,pt,d],color=SM,lw=2.2); a.plot(FIT[i]['t']-x0,A['unsmoothed'][:,pt,d],color=UN,lw=1.6); b.plot(te-x0,sg*E[:,ch],color=KEN,lw=2.2); b.plot(to-x0,sg*Eo[:,ch],color=OUR,lw=2,ls=(0,(4,1.5)))
            a.set_ylabel(lb+'\n(cm)',color=INK); b.set_ylabel('SPARC\n(its units)',color=MUT); b.set_facecolor('#f6f8fb')
        for a in ax:
            a.grid(axis='y',color=GRID,lw=.7); [a.spines[s].set_visible(False) for s in ('top','right','left')]; a.tick_params(length=0)
            for p,s,e in R[i]['seg']:
                if s>x0: a.axvline(s-x0,color=GRID,lw=.8,zorder=0)
        for p,s,e in R[i]['seg']:
            if .5*(s+e)>x0 and not p.endswith('+'): ax[0].text(.5*(s+e)-x0,1.03,p,transform=ax[0].get_xaxis_transform(),ha='center',color=INK,fontsize=14)
        h=[plt.Line2D([],[],marker='o',ls='',color=FILM),plt.Line2D([],[],color=SM,lw=2.4),plt.Line2D([],[],color=UN,lw=2),plt.Line2D([],[],color=KEN,lw=2.4),plt.Line2D([],[],color=OUR,lw=2.2,ls=(0,(4,1.5)))]; fig.legend(h,['Single film frames','Our fit, smoothed','Our fit, no smoothing',"SPARC, Ken's sound",'SPARC, our sound'],loc='upper left',bbox_to_anchor=(.01,1-.42/hh),ncol=5,frameon=False,fontsize=12.5,columnspacing=1.2,handlelength=1.6); ax[-1].set_xlim(0,t[-1]-x0); ax[-1].set_xlabel('Time (s)'); fig.suptitle(f'“{TT[i]}” '+('Heights' if nm=='height' else 'Front to back'),x=.02,ha='left',fontsize=16,y=1-.1/hh); fig.savefig(OUT+f'Sentence {i+1}, {nm}.png',dpi=100); plt.close(fig)
s=find(0,'g'); os.makedirs('/tmp/loop',exist_ok=True); [os.remove('/tmp/loop/'+f) for f in os.listdir('/tmp/loop')]
for n,t in enumerate(np.arange(s[1]-.16,s[2]+.14,.01)):
    fig,ax=plt.subplots(1,3,figsize=(12,5),facecolor='w'); fig.subplots_adjust(left=.01,right=.99,top=.8,bottom=.03,wspace=.02); tract(ax[0],0,t,'unsmoothed'); sparc(ax[1],np.array([np.interp(t,ken_ema(0)[0],x) for x in ken_ema(0)[1].T]),KEN); sparc(ax[2],np.array([np.interp(t,our_ema(0)[0],x) for x in our_ema(0)[1].T]),OUR); [a.set_title(x,fontsize=15,color=INK) for a,x in zip(ax,('Film (green) and our fit',"SPARC, from Ken's sound",'SPARC, from our sound'))]; fig.suptitle(f'/g/ in “soggy”   {round(1000*(t-s[1]))+0:+d} ms from the closure'+('   closed' if s[1]<=t<=s[2] else ''),x=.02,ha='left',fontsize=17); fig.savefig(f'/tmp/loop/{n:03d}.png',dpi=80); plt.close(fig)
os.system(f'ffmpeg -y -v error -framerate 8 -stream_loop 2 -i /tmp/loop/%03d.png -pix_fmt yuv420p -vf "scale=960:-2" "{OUT}The g of soggy, slow loop.mp4"')
