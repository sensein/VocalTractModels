"""Contour tracking by dynamic programming, shared by the soft tissue tracers."""
import numpy as np
CAP=1.0
def dp(cost,smooth,prev=None,wt=0.):
    n,m=cost.shape; r=np.arange(m); c=cost.copy()
    if prev is not None: c=c+np.minimum(wt*(r[None]-prev[:,None])**2,CAP)
    D=np.zeros_like(c); B=np.zeros((n,m),int); D[0]=c[0]; pen=smooth*(r[:,None]-r[None])**2
    for i in range(1,n):
        q=D[i-1][None]+pen; B[i]=q.argmin(1); D[i]=c[i]+q[r,B[i]]
    p=np.zeros(n,int); p[-1]=D[-1].argmin()
    for i in range(n-1,0,-1): p[i-1]=B[i,p[i]]
    return p.astype(float)
def track(cost_t,smooth,wt):
    """Forward then backward temporal pass."""
    T=len(cost_t); P=[dp(cost_t[0],smooth)]
    for t in range(1,T): P.append(dp(cost_t[t],smooth,P[-1],wt))
    Q=[None]*T; Q[-1]=P[-1]
    for t in range(T-2,-1,-1): Q[t]=dp(cost_t[t],smooth,0.5*(P[t]+Q[t+1]),wt*1.5)
    return np.array(Q)
