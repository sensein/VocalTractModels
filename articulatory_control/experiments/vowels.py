import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from vt.inverse import *; from vt.acoustics import *
f=np.arange(50,5000,5.)
for v,F in VOWELS.items():
    x=solve(F); A,L=area_function(full(x)); H=transfer(f,A,L)
    print(v,F,np.round(np.array(fmt(x))).astype(int),'chain',np.round(peaks(f,H)).astype(int),np.round(x,2), np.round(np.array(constrictions(full(x))),2))
