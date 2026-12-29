import sys; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0]); torch.set_num_threads(3); O={}
for k,x,fs in pickle.load(open('/root/sp/rough.in','rb')): c=m.encode(x); O[k]={a:np.asarray(c[a]) for a in ('ema','pitch','loudness','spk_emb','periodicity')}
pickle.dump(O,open('/root/sp/roughf.out','wb')); print(len(O))
