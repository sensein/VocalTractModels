import sys; sys.path[:0]=['/root/ac/listen','/root/ac']; from voice_metrics import *
for i in (0,1): 
    R=pickle.load(open('/root/prac/parts.pkl','rb')); K=voice(sent(i),i); Y=voice(R[('new voice',i)]['raw'],i); 
    for n in sorted(set(q[0] for q in K)): a=np.nanmedian([q[2:] for q in K if q[0]==n],0); b=[q[2:] for q in Y if q[0]==n]; b=np.nanmedian(b,0) if b else a*np.nan; print(i,SEG[i][n][0],'F1 %4.0f %4.0f  F2 %4.0f %4.0f  F3 %4.0f %4.0f  H1H2 %4.1f %4.1f'%(a[6],b[6],a[8],b[8],a[10],b[10],a[0],b[0]))
