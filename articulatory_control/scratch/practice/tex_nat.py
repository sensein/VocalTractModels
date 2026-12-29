import sys; sys.path.insert(0,'/root/prac'); from texture import *
D=pickle.load(open('/root/prac/natdec.pkl','rb')); PT=pickle.load(open('/root/prac/pt.pkl','rb')); S={'learned':[(PT[k]['y'],16000) for k in ('d2','d7','E','H')]}
for v in ('am_michael','am_fenrir','smaller'): S[v]=[(D[(v,k)],16000) for k in ('d2','d7','E','H')]
table(S)
