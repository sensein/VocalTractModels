import sys; A=sys.argv[1:]; sys.argv=['x']; exec(open('/root/sp/enc.py').read().split("if __name__")[0]); torch.set_num_threads(int(A[2]) if len(A)>2 else 4); J=pickle.load(open(A[0],'rb')); O=[]
for k,x,fs in J: c=m.encode(np.asarray(x,'float32')); O.append((k,{a:np.asarray(b) for a,b in c.items() if a in('ema','pitch','loudness','spk_emb')}))
pickle.dump(O,open(A[1],'wb')); print(len(O))
