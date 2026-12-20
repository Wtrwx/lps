"""Shortest signed integer relation among 1^k,...,s^k in l1.
Only the printed k-th root and growth benchmark use floating point.
"""
from fractions import Fraction as F
from math import isqrt, prod
import csv, sys


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def orthogonal(basis):
    n=len(basis)
    mu=[[F(0)]*n for _ in basis]
    D=[]
    for i, v in enumerate(basis):
        for j in range(i):
            mu[i][j]=(dot(v,basis[j])-sum(mu[i][h]*mu[j][h]*D[h] for h in range(j)))/D[j]
        D.append(F(dot(v,v))-sum(mu[i][j]**2*D[j] for j in range(i)))
        assert D[i]>0
    return mu,D


def reduce_basis(B):
    # Unimodular row operations only. Speed has no effect on exhaustiveness.
    mu,D=orthogonal(B)
    t=1
    while t<len(B):
        for h in reversed(range(t)):
            q=round(mu[t][h])
            if q:
                B[t]=[u-q*v for u,v in zip(B[t],B[h])]
                for j in range(h):
                    mu[t][j]-=q*mu[h][j]
                mu[t][h]-=q
        if D[t]>=(F(3,4)-mu[t][t-1]**2)*D[t-1]:
            t+=1
            continue
        B[t-1],B[t]=B[t],B[t-1]
        # Rebuild the Gram data after each swap to avoid stale projections.
        mu,D=orthogonal(B)
        t=max(1,t-1)


def shortest(s,k):
    P=[j**k for j in range(1,s+1)]
    B=[[-P[i]]+[int(j==i) for j in range(1,s)] for i in range(1,s)]
    reduce_basis(B)
    mu,D=orthogonal(B)
    assert all(dot(v,P)==0 for v in B)
    assert prod(D)==dot(P,P)
    def one(v):return sum(map(abs,v))
    best=min(B,key=one)
    n=len(B)
    x=[0]*n
    def visit(i,partial):
        nonlocal best
        if i<0:
            if any(x):
                y=[dot(x,col) for col in zip(*B)]
                assert partial==dot(y,y) and dot(y,P)==0
                if one(y)<one(best):best=y
            return
        radius=(F((one(best)-1)**2)-partial)/D[i]
        if radius<0:return
        center=-sum((mu[j][i]*x[j] for j in range(i+1,n)),F(0))
        p,q=center.as_integer_ratio()
        r=isqrt((radius*q*q).__floor__())
        for z in range(-((r-p)//q),(p+r)//q+1):
            x[i]=z
            visit(i-1,partial+D[i]*(z-center)**2)
    visit(n-1,F(0))
    return best


if __name__=='__main__':
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['s','k','min_length','kth_root','limit','coefficients'])
    for s in range(2,8):
        for k in [5,6,7,8,9,10,12,16,20,30,40,60,100,150,200]:
            v=shortest(s,k)
            m=sum(map(abs,v))
            assert sum(t*i**k for i,t in enumerate(v,1))==0 and m>=k
            out.writerow((s,k,m,'%.6f'%m**(1/k),'%.6f'%s**(1/(s-1)),' '.join(map(str,v))))
        sys.stdout.flush()
