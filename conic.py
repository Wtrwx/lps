"""Diagonal conic descent for a pair ratio on the fifth-power surface."""
from math import gcd, isqrt, prod
from itertools import product
from functools import lru_cache
import ratios
if not __debug__:raise RuntimeError("Run with assertions enabled")
P=ratios.primes_to(50000)


@lru_cache(None)
def factors(z):
    z=abs(z)
    assert z>0
    out=[]
    for p in P:
        if p*p>z:break
        if z%p==0:
            out.append(p)
            while z%p==0:z//=p
    if z>1:
        if z>P[-1]**2:raise ValueError("Extend prime table for factoring",z)
        out.append(z)
    return tuple(out)


def squarefree(z):
    assert z
    r=1
    for p in factors(z):
        while z%(p*p)==0:
            r*=p
            z//=p*p
    return z,r


def rootmod(a,p):
    a%=p
    if p==2 or a==0:return a
    if pow(a,(p-1)//2,p)!=1:return None
    s,q=0,p-1
    while q%2==0:q//=2;s+=1
    z=2
    while pow(z,(p-1)//2,p)==1:z+=1
    c=pow(z,q,p)
    t=pow(a,q,p)
    x=pow(a,(q+1)//2,p)
    while t!=1:
        i,u=0,t
        while u!=1:i+=1;u=u*u%p
        assert 1<=i<s
        b=pow(c,2**(s-i-1),p)
        s=i
        c=b*b%p
        x=x*b%p
        t=t*c%p
    assert (x*x-a)%p==0
    return x


def primitive(V):
    V=tuple(V)
    g=gcd(*V)
    assert g>0
    return tuple(a//g for a in V)


def legendre(d,b):
    # Find x^2 = d y^2 + b z^2 by descent in the squarefree coefficients.
    if d==1:return (1,1,0)
    if b==1:return (1,0,1)
    if d<0 and b<0:return
    if abs(d)>abs(b):
        ret=legendre(b,d)
        if ret:
            x,y,z=ret
            return x,z,y
        return
    r,q=0,1
    for p in factors(b):
        v=rootmod(d,p)
        if v is None:return
        r+=q*((v-r)*pow(q,-1,p)%p)
        q*=p
    assert q==abs(b)
    r=min(r,abs(b)-r)
    assert (r*r-d)%b==0
    k,h=squarefree((r*r-d)//b)
    assert abs(k)<abs(b)
    ret=legendre(d,k)
    if ret:
        x,y,z=ret
        ans=primitive([x*r+d*y,x+y*r,k*h*z])
        a,u,v=ans
        assert a*a==d*u*u+b*v*v
        return ans


def extended(a,b):
    x,y,u,v=1,0,0,1
    while b:
        k=a//b
        a,b=b,a%b
        x,u=u,x-k*u
        y,v=v,y-k*v
    if a<0:a,x,y=-a,-x,-y
    assert a>=0
    return a,x,y


def det(V):
    (a,b,c),(x,y,z),(u,v,w)=V
    return a*(y*w-v*z)-b*(x*w-u*z)+c*(x*v-u*y)


def complement(pt):
    a,b,c=pt
    if a==b==0:return (1,0,0),(0,1,0)
    g,x,y=extended(a,b)
    f,h,j=extended(g,c)
    assert f==1
    M=(-y,x,0)
    N=(-a//g*j,-b//g*j,h)
    assert abs(det([pt,M,N]))==1
    return M,N


def model(m,n):
    assert 0<m<n and gcd(m,n)==1
    A,B=m**5,n**5
    d,d0=squarefree(m*n)
    b,b0=squarefree(5*m*(A-B))
    sol=legendre(d,b)
    if sol is None:return
    x,y,z=sol
    # m X²-n Y²=5(A-B) Z² with X=5m²(U+W), Y=5n²(V+W), Z=2W
    assert x*x==d*y*y+b*z*z
    W=5*m**3*n*n*d0*z
    pt=primitive([2*x*n*n*d0*b0-W,2*y*m**3*b0-W,W])
    def pol(L,R):
        a,c,t=L
        r,s,u=R
        return 5*A*(a+t)*(r+u)-5*B*(c+t)*(s+u)-4*(A-B)*t*u
    assert pol(pt,pt)==0
    M,N=complement(pt)
    def point(L):
        r,s=pol(L,L),2*pol(L,pt)
        return tuple(r*p-s*v for p,v in zip(pt,L))
    Q,R,S=point(M),point(N),point([a+b for a,b in zip(M,N)])
    rows=[(x,z-x-y,y) for x,y,z in zip(Q,R,S)]
    assert abs(det(rows))==4*100*A*B*(B-A)
    g=gcd(*(v for row in rows for v in row))
    rows=[tuple(x//g for x in row) for row in rows]
    for a in range(5):
        v=tuple(a*a*x+a*y+z for x,y,z in rows)
        assert pol(v,v)==0
    return rows


def unit(x,p):
    v=0
    assert x
    while x%p==0:v+=1;x//=p
    return v,x


def squareclass(u,p):
    if p==2:return u%8
    return 1 if pow(u,(p-1)//2,p)==1 else -1


def local_classes(rows,p,depth):
    # P^1(Z_p) with at least one parameter a unit.
    ans=set()
    classes=(1,3,5,7) if p==2 else (-1,1)
    allclasses=set(product((0,1),classes))
    def branch(a,b,i,first):
        possible=allclasses
        for x,y,z in rows:
            t=x*a*a+y*a*b+z*b*b
            if t==0:continue
            j,u=unit(t,p)
            if j>=i:continue
            res=1 if p!=2 else 2**min(3,i-j)
            val=squareclass(u,p)
            possible={(v,r) for v,r in possible if v==j%2 and (r==val if p!=2 else (r-val)%res==0)}
            if not possible:return
        if i>=depth or possible<=ans:
            ans.update(possible)
            return
        for u in range(p):
            if first:branch(a+u*p**i,1,i+1,True)
            else:branch(1,b+u*p**i,i+1,False)
            if possible<=ans:break
    branch(1,0,1,False)
    for a in range(p):
        if ans==allclasses:break
        branch(a,1,1,True)
    return ans


def sieve(m,n,bound=97,details=False):
    rows=model(m,n)
    if rows is None:return []
    D=abs(det(rows))
    supp=sorted(set(factors(m)+factors(n)+factors(n**5-m**5)+(2,5)))
    supp=[p for p in supp if D%p==0]
    rem=D
    for p in supp:
        while rem%p==0:rem//=p
    assert rem==1
    vals=[-1,1]
    for p in supp:
        vals.extend([p*v for v in vals])
    for p in sorted(set(supp+[p for p in P if p<=bound])):
        if p>1000:continue
        if p==2:depth=11
        elif p in supp:depth=min(12,unit(D,p)[0]+2) if p<20 else 3
        else:depth=1
        allowed=local_classes(rows,p,depth)
        def ok(h):
            v,u=unit(h,p)
            return (v,squareclass(u,p)) in allowed
        vals=[h for h in vals if ok(h)]
        if details:print(p,allowed,len(vals))
        if not vals:break
    return vals


if __name__=='__main__':
    F=ratios.filters()
    for m,n in ratios.candidates(100,F):
        print(m,n,sieve(m,n),flush=True)
