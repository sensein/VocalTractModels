"""Figures: pitch, intensity, and movements of the two film sentences on one clock, and the lags."""
import sys; sys.path.insert(0,'/root/ac/listen'); from film_stages import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
KEN,OURS,FIT,INK,MUT,GRID='#257de0','#f47230','#00b894','#191919','#666666','#e1e0d9'; plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':INK,'axes.labelcolor':MUT,'xtick.color':MUT,'ytick.color':MUT,'axes.edgecolor':GRID}); T_=pickle.load(open('/root/prac/rough_tracks.pkl','rb')); O='/mnt/project-files/ken-stevens-film/sparc against film/'; Q=pickle.load(open('/root/prac/st_map.pkl','rb'))['PK']
ROW=[('Pitch\n(semitones)',None),('Intensity\n(dB)',None),('Tongue back\nheight',1),('Tongue blade\nfront-back',2),('Tongue tip\nheight',5),('Jaw\nheight',7),('Lower lip\nheight',11),('Upper lip\nheight',9)]; db=lambda x:20*np.log10(np.maximum(x/np.percentile(x,95),1e-2)); TT=['Why did Ken set the soggy net on top of his deck?','I have put blood on her two clean yellow shoes.']
for i,r in enumerate(S):
    t=r['t']-r['t'][0]; k,o=r['fe']['film'],r['fe']['picown']; w=ok(r); fig,ax=plt.subplots(len(ROW),1,figsize=(11,11.2),sharex=True,facecolor='#ffffff'); fig.subplots_adjust(left=.13,right=.985,top=.905,bottom=.05,hspace=.16)
    for a,(n,c) in zip(ax,ROW):
        a.set_facecolor('#ffffff'); a.grid(axis='y',color=GRID,lw=.6); [a.spines[s].set_visible(False) for s in('top','right','left')]; a.tick_params(length=0); a.set_ylabel(n,rotation=0,ha='right',va='center',labelpad=8,color=INK)
        for p,s,e in r['seg']:
            if s-r['t'][0]>0: a.axvline(s-r['t'][0],color=GRID,lw=.6,zorder=0)
        if n.startswith('Pitch'):
            v=(k['per']>.6)&w; st=lambda f,m:np.where(m,12*np.log2(f/np.median(k['pitch'][v])),np.nan); a.plot(t,st(k['pitch'],v),color=KEN,lw=2,label="Ken's sound, read by SPARC"); a.plot(t,st(o['pitch'],(o['per']>.6)&w),color=OURS,lw=2,ls=(0,(4,1.5)),label="Our model's sound, smoothed fit"); a.plot(t,st(T_[('pitch unsmoothed fit',i)],(o['per']>.6)&w),color=FIT,lw=1.6,label="Our model's sound, no smoothing")
            for p,s,e in r['seg']:
                x=.5*(s+e)-r['t'][0]
                if 0<x<t[-1] and not p.endswith('+'): a.text(x,1.04,p,transform=a.get_xaxis_transform(),ha='center',color=MUT,fontsize=9)
            a.legend(loc='lower left',bbox_to_anchor=(-.005,1.2),ncol=3,frameon=False,fontsize=9.5,handlelength=2.4,columnspacing=1.6)
        elif n.startswith('Intens'): a.plot(t,db(k['loud']),color=KEN,lw=2); a.plot(t,db(o['loud']),color=OURS,lw=2,ls=(0,(4,1.5))); a.plot(t,db(T_[('loud unsmoothed fit',i)]),color=FIT,lw=1.6); a.set_ylim(-42,4)
        else: g=lambda x:x-x[w].mean(); a.plot(t,g(r['ref'][:,c]),color=KEN,lw=2); a.plot(t,g(T_[('heard unsmoothed fit',i)][:,c]),color=FIT,lw=1.6); a.plot(t,g(r['heard picown'][:,c]),color=OURS,lw=2,ls=(0,(4,1.5))); a.set_ylim(-4.4,4.4)
    ax[-1].set_xlabel('Time (s)'); ax[-1].set_xlim(0,t[-1]); fig.suptitle(f'“{TT[i]}”: pitch, intensity, and movement',x=.02,y=.985,ha='left',fontsize=13,color=INK); fig.savefig(O+f'Sentence {i+1}, pitch, intensity, and movement, without smoothing.png',dpi=130); plt.close(fig)

