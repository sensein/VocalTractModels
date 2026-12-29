import sys; sys.path.insert(0,'/root/ac'); sys.path.insert(0,'/root/prac'); from texture import *; from control.speak import finish; from scipy.io import wavfile; import glob
M={'i':'iy','ɪ':'ih','ɛ':'eh','æ':'ae','ɑ':'aa','ʊ':'uh','ə':'ax','oʊ':'ow','aɪ':'ay','n':'n','z':'z','s':'s','w':'w'}; D={}
def add(who,p,z):
    F=f0(z,16000)
    if np.isnan(F).all(): return
    q=source(z,F); D.setdefault((p,who),[]).append([q['h1h2'],q['pulse'],np.nanmedian(F),np.std(z[320:-320])])
for f in sorted(glob.glob('/root/timit/d/timit/*-m*/s*.wav')):
    fs,y=wavfile.read(f); y=y/np.sqrt((y.astype(float)**2).mean())
    for l in open(f.replace('.wav','.phn')):
        a,b,p=l.split(); a=int(a);b=int(b)
        if p in M.values() and b-a>800: add('people',p,y[max(0,a-300):b+300])
for k,r in [(k,r) for n,k,r in pickle.load(open('/root/prac/tex.pkl','rb')) if n=='base']:
    y=finish(r['raw'],True); y=y/np.sqrt((y**2).mean())
    for p,a,b in r['seg']:
        if p in M and b-a>.05: add('model',M[p],y[int(a*16000)-300:int(b*16000)+300])
for p in M.values(): print(p,*[(w,np.nanmedian(D[p,w],0).round(1),len(D[p,w])) for w in ('people','model') if (p,w) in D])
