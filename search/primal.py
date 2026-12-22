import numpy as np, sys
exec(open('lp1.py').read().split('grid=np.arange')[0])
grid=np.arange(0.005,Smax,0.01)
r=solve(grid); B=r.x[-1]; dl=B/(1+B)
y=-r.ineqlin.marginals  # weights on grid points
idx=np.where(y>1e-10)[0]
p=y[idx]/y[idx].sum()
# cluster
print('support s:',[(round(grid[i],3),round(pp,5)) for i,pp in zip(idx,p)])
rr=np.arange(0,3.001,0.05)
phi=lambda R: dl+(1-dl)*np.array([np.sum(p*Om(R*grid[idx])) if R>0 else 1 for R in np.atleast_1d(R)])
ph=phi(rr)
for R,v in zip(rr,ph): print(round(R,2), round(v,5))
