"""The /g/ of "soggy": tongue back in every stage, on one time axis."""
import sys; sys.path[:0]=['/root/ac/listen','/root/ac']; from film_smoothness import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B,O_,A_,INK,MUT,GRID='#257de0','#f47230','#00b894','#191919','#666666','#e6e6e6'; plt.rcParams.update({'font.size':10,'text.color':INK,'xtick.color':MUT,'ytick.color':MUT}); r=R[0]; t=r['t']; g=[s for s in r['seg'] if s[0]=='g'][0]; x=1000*(t-g[1]); m=(x>-230)&(x<330)
import film.say as SAY
FPS=30.005; F=pickle.load(open('/root/prac/st_raw.pkl','rb')); q=SAY.Q_[0]; k=np.arange(len(F['raw'])); ts=(k+48)/FPS; ts=ts+np.array([float(q['lag'].at(v)) for v in ts]); xs=1000*(ts-g[1]); mk=(xs>-230)&(xs<330); se=F['se']
fig,ax=plt.subplots(2,1,figsize=(9,7.2),sharex=True,facecolor='w'); fig.subplots_adjust(left=.1,right=.80,top=.88,bottom=.08,hspace=.3)
for a in ax: a.axvspan(0,1000*(g[2]-g[1]),color='#f2f2f2',lw=0); a.grid(axis='y',color=GRID,lw=.7); [a.spines[s].set_visible(False) for s in('top','right','left')]; a.tick_params(length=0)
ax[0].errorbar(xs[mk],F['raw'][mk],yerr=2*se,fmt='o',ms=7,color=A_,lw=1.2); ax[0].plot(xs[mk],F['smooth'][mk],color=A_,lw=2); ax[0].plot(x[m],r['picown'][m,6],color=MUT,lw=2); T_=pickle.load(open('/root/prac/rough_tracks.pkl','rb')); ax[0].plot(x[m],T_[('unsmoothed fit',0)][m,6],color=O_,lw=2); ax[0].set_title('In the film: height of the tongue back (cm from a fixed point)',loc='left',fontsize=11,color=INK)
c=lambda v:v-v[ok(r)].mean(); ax[1].plot(x[m],c(r['ref'][:,1])[m],color=B,lw=2); ax[1].plot(x[m],c(T_[('heard unsmoothed fit',0)][:,1])[m],color=O_,lw=2); ax[1].plot(x[m],c(PK[0]['picown'][:,1])[m],color=MUT,lw=2); ax[1].set_title("In SPARC's units, which are another mouth's: height of the tongue back",loc='left',fontsize=11,color=INK); ax[1].set_xlabel('Time from the closure of /g/ (ms); gray band = closure',color=MUT)
def lab(a,items):
    y0,y1=a.get_ylim(); pos=[]
    for y,s,col in sorted(items): 
        while pos and y-pos[-1]<.13*(y1-y0): y+=.01*(y1-y0)
        pos.append(y); a.plot([1.012],[(y-y0)/(y1-y0)],'s',color=col,ms=7,transform=a.transAxes,clip_on=False); a.text(1.03,(y-y0)/(y1-y0),s,transform=a.transAxes,va='center',fontsize=9.5,color=INK)
e=np.flatnonzero(mk)[-1]; em=np.flatnonzero(m)[-1]; lab(ax[0],[(F['raw'][e]+.25,'Single frames,\n2 errors (dots);\ntrace (line)',A_),(r['picown'][em,6],"Our fit, smoothed",MUT),(T_[('unsmoothed fit',0)][em,6],'Our fit, no smoothing',O_)]); lab(ax[1],[(c(r['ref'][:,1])[em],"Ken's sound",B),(c(T_[('heard unsmoothed fit',0)][:,1])[em],'Our sound,\nno smoothing',O_),(c(PK[0]['picown'][:,1])[em],'Our fit through\nthe affine map',MUT)])
fig.suptitle('The /g/ of “soggy”: the affine map makes the movement smooth, not the fit',x=.02,ha='left',fontsize=13); fig.savefig('/mnt/project-files/ken-stevens-film/sparc against film/The g of soggy in every stage.png',dpi=130)
