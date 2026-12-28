import csv,sys,json,numpy as np
R=list(csv.DictReader(open(sys.argv[1]))); g=lambda k:np.array([float(r[k]) if r[k] not in('','nan') else np.nan for r in R]); T=g('time_s'); P=g('velum_port_cm')
S=json.load(open('/mnt/project-files/articulatory-control/results/sentence_segments.json')); L={1:(47.12,.040,50.79,-.020),2:(52.16,-.065,55.40,-.140)}
for n in (1,2):
    t0,l0,t1,l1=L[n]; o=[]; s=[(q[1],q[2],q[3]) for q in S if q[0]==n]
    for j,(p,a,b) in enumerate(s):
        t=np.arange(a,b,.005); lag=l0+(l1-l0)/(t1-t0)*(t-t0); v=1.5*np.maximum(np.interp(t-lag,T,P)-.03,0); o.append('%s %.2f/%.2f'%(p,np.nanmedian(v),np.nanmax(v)))
    print(n,'median/max port cm2:',' | '.join(o))
