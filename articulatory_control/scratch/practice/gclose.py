import sys; sys.path.insert(0,'/root/ac/listen'); import numpy as np,pickle; s=open('/root/prac/st_data.py').read(); exec(s[:s.index("fs,a=wavfile")]); PT=pickle.load(open('/root/prac/points.pkl','rb')); st=pickle.load(open('/root/prac/st.pkl','rb'))
print('angles',np.degrees(ANG).round()); G={}
for j in (0,1):
    q=SAY.Q_[j]; p=PT[('film',('picown',j))]; pv=PT[('film',('v3',j))]; tm=float(p['t0'])+np.arange(len(p['P']))*.005; R=np.stack([rays(x) for x in np.asarray(p['P'],float)]); r=st[j]
    for n,(ph,a,b) in enumerate(SEG[j]):
        if ph in 'kg':
            tt=np.arange(a-.12,b+.14,1/FPS); k=np.unique(np.round((np.arange(a-.13,b+.15,.01)-np.array([float(q['lag'].at(x)) for x in np.arange(a-.13,b+.15,.01)]))*FPS).astype(int)-48); T=(k+48)/FPS; T=T+np.array([float(q['lag'].at(x)) for x in T]); c=[4,5,6,7,8]
            m=np.interp(T,tm,R[:,5:8].max(1)*0+R[:,6]); print('\n',j+1,ph,'closure %.3f to %.3f'%(a,b)); 
            for nm,V in (('single frame',raw[k][:,3:9]),('smoothed trace',smo[k][:,3:9]),('model fit',np.stack([np.interp(T,tm,R[:,i]) for i in range(3,9)],1))): print(nm.ljust(15),'\n'.join(' '*0+' '.join('%.2f'%x for x in V[:,i])+'   angle %d'%np.degrees(ANG[3+i]) for i in (1,3,5)))
            print('time            '+' '.join('%.0f'%(1000*(x-a)) for x in T)); print('SPARC back height',np.interp(T,r['t'],r['ref'][:,1]).round(1).tolist())
