#!/usr/bin/env python3
"""sdp3.py -- float prototype: two-point LP (Davies) + anchored three-point SDP in R^d.  Written with AI Assistant.
usage: sdp3.py d  ; env R (comma radii), L, K, TMAX"""
import sys, os, math, time, numpy as np, cvxpy as cp
from scipy.special import jv, gammaln, eval_gegenbauer, roots_jacobi, comb
E=lambda k,v: os.environ.get(k,v); log=lambda *a: print(*a, flush=True); T0=time.time()
d=int(sys.argv[1]); nu=d/2-1; J=(d-1)//2
L=int(E('L','16')); K=int(E('K','12')); USE3=int(E('USE3','1'))
R=[float(x) for x in E('R','0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8').split(',')]; n=len(R)
lg=gammaln(nu+1)+nu*np.log(2)
def jt(l,z):  # Gamma(nu+1) 2^nu J_{nu+l}(z)/z^nu ; jt(0,.)=Omega
    z=np.asarray(z,float); out=np.empty_like(z); small=z<1e-8
    out[~small]=np.exp(lg)*jv(nu+l,z[~small])/z[~small]**nu
    out[small]=1.0 if l==0 else 0.0
    return out
def hj(j,t): return t**j*jt(j,t)
TMAX=float(E('TMAX','80'))
TMID=float(E('TMID','300'))
tg=np.unique(np.concatenate([np.arange(0.02,TMAX,float(E('DT','0.02'))),np.arange(TMAX,TMID,float(E('DT2','0.25'))),np.geomspace(TMID,20000,int(E('NFAR','100')))]))
nt=len(tg)
mu=cp.Variable(nt,nonneg=True); minf=cp.Variable(nonneg=True); dl=cp.Variable()
cons=[dl+cp.sum(mu)+minf==1]
cons.append(dl+jt(0,tg)@mu==0)
for j in range(1,J+1):
    lim=1.0 if (j==J and 2*J==d-1) else 0.0
    if lim: log('warning: borderline j, ignoring inf mass for it')
    cons.append(hj(j,tg)@mu==0)
rr=np.arange(0.01,4.0,0.01)
Phi=jt(0,np.outer(rr,tg))
cons.append(dl+Phi@mu>=0)
def phi(r): return dl+jt(0,r*tg)@mu
if USE3:
    al=nu-0.5
    xq,wq=roots_jacobi(80,al,al); wq=wq/wq.sum()
    def P(l,c): return eval_gegenbauer(l,nu,c)/eval_gegenbauer(l,nu,1.0)
    h=[1.0]+[(nu+l)/nu*eval_gegenbauer(l,nu,1.0) for l in range(1,L+1)]
    Pq=np.array([P(l,xq) for l in range(L+1)])  # (L+1, nq)
    Bq=np.array([comb(K,a)*((1+xq)/2)**a*((1-xq)/2)**(K-a) for a in range(K+1)])
    e=Bq@(Pq*wq).T   # e[a,l]=int P_l b_a dsigma
    ib=Bq@wq          # int b_a
    M=[cp.Variable((n,n),symmetric=True) for l in range(L+1)]
    ph=[phi(r) for r in R]
    for l in range(L+1):
        if l==0:
            Z=cp.Variable((n+1,n+1),PSD=True); cons.append(Z[0,0]==1)
            for i in range(n): cons.append(Z[0,i+1]==ph[i])
            cons.append(Z[1:,1:]==M[0])
        else: cons.append(M[l]>>0)
    for i in range(n): cons.append(sum(h[l]*M[l][i,i] for l in range(L+1))<=ph[i])
    for i in range(n):
        for j in range(i,n):
            for a in range(K+1):
                s=sum(h[l]*e[a,l]*M[l][i,j] for l in range(L+1) if abs(e[a,l])>1e-15)
                cons += [s>=0, s<=ph[i]*ib[a], s<=ph[j]*ib[a], s>=(ph[i]+ph[j]-1)*ib[a]]
                U=sum(h[l]*e[a,l]*jt(l,R[i]*tg)*jt(l,R[j]*tg) for l in range(K+1))
                cons.append(s<=dl*ib[a]+U@mu)
    ext=R+[1.0]
    for l in range(L+1):
        G=[[None]*(n+1) for _ in range(n+1)]
        for a in range(n+1):
            for b in range(n+1):
                ex=jt(l,ext[a]*tg)*jt(l,ext[b]*tg)@mu + (dl if l==0 else 0)
                if a<n and b<n: ex=ex-M[l][a,b]
                G[a][b]=ex
        Gm=cp.bmat(G); cons.append((Gm+Gm.T)/2>>0)
prob=cp.Problem(cp.Maximize(dl),cons)
log('built %.0fs nt %d'%(time.time()-T0,nt))
import json
prob.solve(solver=E('SOLVER','CLARABEL'),verbose=bool(int(E('VERB','0'))),**json.loads(E('SOPT','{}')))
D=dl.value; log(prob.status,'d',d,'delta %.10f'%D,'1/delta %.4f'%(1/D),'minf',minf.value,'(%.0fs)'%(time.time()-T0))
