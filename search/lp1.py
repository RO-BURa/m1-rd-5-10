import numpy as np, sys
from scipy.special import jv, gammaln
from scipy.optimize import linprog
d=int(sys.argv[1]); Smax=float(sys.argv[2]) if len(sys.argv)>2 else 150
nu=d/2-1; J=(d-1)//2
lg=gammaln(nu+1)+nu*np.log(2)
def Om(s): return np.exp(lg)*s**(-nu)*jv(nu,s)
def h(j,s): return np.exp(lg - j*np.log(nu))*s**(j-nu)*jv(nu+j,s)
def solve(grid, pairs=[], vr=[]):
    # vars: c0..cJ, w_k, v_k, B ; minimize B
    cols=[ [h(j,grid)] for j in range(J+1)]
    A=[h(j,grid) for j in range(J+1)]
    for (r1,r2) in pairs: A.append(Om(r1*grid)+Om(r2*grid)-1)
    for r in vr: A.append(-Om(r*grid))
    A=np.array(A).T  # rows: G(s_i) + B >=0 -> -G - B <= 0
    n=A.shape[1]
    Aub=np.hstack([-A,-np.ones((len(grid),1))]); bub=np.zeros(len(grid))
    eq=np.zeros(n+1); eq[0]=1; 
    k=J+1
    for _ in pairs: eq[k]=1; k+=1
    for _ in vr: eq[k]=-1; k+=1
    cvec=np.zeros(n+1); cvec[-1]=1
    bounds=[(None,None)]*(J+1)+[(0,None)]*(len(pairs)+len(vr))+[(None,None)]
    r=linprog(cvec,A_ub=Aub,b_ub=bub,A_eq=eq[None,:],b_eq=[1],bounds=bounds,method='highs')
    return r
grid=np.arange(0.005,Smax,0.01)
r=solve(grid)
B=r.x[-1]; print('d',d,'J',J,'B',B,'m1<=',B/(1+B),'chi>=',1+1/B)
print('c',r.x[:J+1])
