import numpy as np, sys
exec(open('lp1.py').read().split('grid=np.arange')[0])
grid=np.arange(0.005,Smax,0.01)
rs=np.round(np.arange(0.05,2.01,0.05),3)
pairs=[(a,b) for a in rs for b in rs if a<=b and b-a<=1+1e-9 and a+b>=1-1e-9]
vr=list(np.arange(0.05,3.0,0.05))
for name,P,V in [('pairs',pairs,[]),('F>=0',[],vr),('both',pairs,vr)]:
    r=solve(grid,P,V); B=r.x[-1]
    print(d,name,'B',B,'m1<=',B/(1+B),'chi>=',1+1/B)
    x=r.x; k=J+1
    act=[(P[i],x[k+i]) for i in range(len(P)) if x[k+i]>1e-9]; print('  active pairs',act[:10])
    k+=len(P); actv=[(V[i],x[k+i]) for i in range(len(V)) if x[k+i]>1e-9]; print('  active v',actv[:10])
