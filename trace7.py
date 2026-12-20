"""Rigidity of a cyclic family of six powers for every k>=7.

Write r=z+1/z and let ω be a primitive cube root of unity. For rational
a,b,c put F(z)=a(z²+z^-2)+b(z+z^-1)+c. Equality of the two polynomials
sum_{i=0}^2 F(ω^i z)^k = sum_{i=0}^2 G(ω^i z)^k implies F=G
(F=±G for even k).
For z=(s+t√-3)/(s-t√-3), these are rational quartics in s,t after
clearing (s²+3t²)^2. The statement concerns identities only.

Proof for 7<=k<=19 over Q_p with p=59 (p=71 for k=15,16). T(F) is the
vector of Laurent coefficients of F^k at 0,3,...,3 floor(2k/3).
The sum is three times the corresponding symmetric Laurent polynomial.
Finite checks below show that [a:b:c] -> [T] is everywhere defined
and injective over F_p, with full tangent rank except [0:0:1] and, for
k=7,8,10, also [1:±1:0]. On each nonsingular residue disk, if two
points first differ at an order p^e then their normalized images differ
at the same order by the differential modulo p. It remains to prove
injectivity on the exceptional disks.

At [0:0:1] set c=1. For two points (a,b),(A,B) in the disk, take
j=min(v(a),v(A),2v(b),2v(B)) with v(p)=1. If j is infinite we are done.
With ρ=√p and λ=ρ^j scale the pairs to (a/λ²,b/λ) and (A/λ²,B/λ).
These are integral over Z_p[ρ], whose residue field is still F_p. The
functions T_i/T_0 for i=1..floor(2k/3) (index i means exponent 3i) in these new
variables, divided by λ^(3i), are integral on the disk. Modulo ρ their
values and differentials are those of [z^(3i)] (1+bz+az²)^k, because
negative modes increase the weight, T_0≡1. These functions are
injective on F_p² with rank 2 away from (0,0), checked below. At least
one point has nonzero reduction so the same first-difference proof works.

At [1:1:0] use (a,b,c)=(3,3+u-v,2u+v), u,v small. In the symmetric
Laurent polynomial use w=z³+z^-3+2 and denote its coefficients by S_i.
Their leading terms are checked below. For k=7 set L=S_3/S_4 divided by its
unit linear coefficient so L=u+11u²/18-uv/9+O(3). Then u can be
solved in integral power series of L,v with u=L-11L²/18+Lv/9+O(3),
converging when L,v∈pZ_p. Compare two points with this same L and
different v,V. Divide differences of S_i/S_4 by v-V. For i=2 their
first homogeneous part is a unit times (4/9)L³. Indeed S_2/S_4 is a
unit constant times u³(1-5u/18+v/9)+O(5). For i=1 the corresponding
part is a linear combination of L^5 and h_5(v,V), the coefficient of
h_5 being a unit, and for i=0 it is a unit times h_6(v,V), where
h_j(v,V)=sum_{i=0}^j v^i V^(j-i). This follows directly from the
computed terms, and division of a power series difference lowers total
degree by at most one. Scale the triple (L,v,V) by its common power
of p and reduce the leading parts. Their vanishing forces L=0 and
h_5=h_6=0 in the residue field, hence v=V=0 by h_6-v h_5=V^6.
This contradicts primitivity. The other disk follows by z -> -z.
For k=8,10 let n=floor(2k/3). Normalize S_i/S_n by dividing by its
unit leading coefficient and call the result P_i for i=n-1,n-2,n-3.
Set L=P_(n-1)-1 so v is an integral power series in L,u and
dv/du at the origin with L fixed is 33/5, 143/14 respectively. Compare
(L,u,v) to (L,U,V) and divide differences by u-U, which is nonzero
for distinct points. The difference of P_(n-2) divided this way has
leading part u+U. The expression P_(n-3) - P_(n-2)^2 starts with
u^4(-23u/15 + 5v/9), u^4(-55u/27 + 14v/27) respectively. On U=-u
the first homogeneous part of its divided difference is therefore
(32/15)u^4, (88/27)u^4 respectively. After rescaling (L,u,U) to a
primitive triple and reducing, this forces u=U=0. But the first part
of the divided difference of S_0/S_n then reduces to a unit times v^(k-1)
since v=V to first order and dv/du is a unit. Hence v and L also
reduce to zero, a contradiction. Again the negative disk is equivalent.
Equality of kth powers fixes the rational scaling up to sign for even k.

For k>=20 any at most six pairwise nonproportional complex binary quartics
have linearly independent kth powers. Otherwise take a minimal dependence
of size s, divide out the common factor, and let D be the resulting
degree (1<=D<=4). A Wronskian of any s-1 of the powers is nonzero, and
changing the omitted member scales it by a nonzero constant. Its degree
on P^1 is (s-1)(kD-s+2), from differentiating up to order s-2 and
changing charts. At any point omit a form nonzero there. Factoring out
at least k-s+2 copies of every remaining form from its derivative column
in the valuation bound gives (s-1)(kD-s+2) >= sD(k-s+2), hence
k <= s(s-2)-(s-1)(s-2)/D <= 19. Clear denominators in F and G using z².
No nonconstant F has two proportional rotations because opposite nonzero
modes ±1 or ±2 give different cube roots of unity, and no such rotation
by ω or ω² is symmetric. So each nonconstant orbit must match the other
term by term. Constants are immediate.
"""
from collections import defaultdict
from itertools import product

if not __debug__:raise RuntimeError("enable assertions")
p=59

def conv(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c

def power(a,k):
    b=[1]
    for _ in range(k):b=conv(a,b)
    return b

def rank(mat):
    a=[list(r) for r in mat]
    m,n=len(a),len(a[0])
    r=0
    for j in range(n):
        for i in range(r,m):
            if a[i][j]%p:
                a[i],a[r]=a[r],a[i]
                inv=pow(a[r][j],-1,p)
                for l in range(r+1,m):
                    d=inv*a[l][j]%p
                    a[l]=[(x-d*y)%p for x,y in zip(a[l],a[r])]
                r+=1
                break
    return r

def finite(k):
    seen=set()
    singular=set()
    for i in range(3):
        for tail in product(range(p),repeat=i):
            a,b,c=point=(0,)*(2-i)+(1,)+tail
            f=[a,b,c,b,a]
            g=power(f,k-1)
            t=[x%p for x in conv(g,f)[2*k::3]]
            assert any(t)
            h=pow(next(x for x in t if x),-1,p)
            key=tuple(x*h%p for x in t)
            assert key not in seen
            seen.add(key)
            mat=[conv(g,r)[2*k::3] for r in ([1,0,0,0,1],[0,1,0,1,0],[0,0,1,0,0])]
            if rank(mat)<3:singular.add(point)
    assert len(seen)==p*p+p+1
    assert singular==({(0,0,1),(1,1,0),(1,p-1,0)} if k in (7,8,10) else {(0,0,1)})
    seen=set()
    for a,b in product(range(p),repeat=2):
        v=power([1,b,a],k-1)
        key=tuple(u%p for u in conv(v,[1,b,a])[3::3])
        assert key not in seen
        seen.add(key)
        if (a,b)!=(0,0):
            assert rank([conv(v,r)[3::3] for r in ([0,1,0],[0,0,1])])==2
    print(k,"projective and weighted tests passed",p*p+p+1,len(seen))

def expansions(k):
    d={(0,0,0):1}
    for _ in range(k):
        e=defaultdict(int)
        for (l,i,j),x in d.items():
            for t in (-2,-1,1,2):e[l+t,i,j]+=3*x
            for t in (-1,1):e[l+t,i+1,j]+=x;e[l+t,i,j+1]-=x
            e[l,i+1,j]+=2*x
            e[l,i,j+1]+=x
        d=e
    polys=[[2],[-2,1]]
    for _ in range(2,2*k//3+1):
        h=conv(polys[-1],[-2,1])
        for i,c in enumerate(polys[-2]):h[i]-=c
        polys.append(h)
    polys[0]=[1]
    S=[defaultdict(int) for _ in polys]
    for (l,i,j),x in d.items():
        if l>=0 and l%3==0:
            for t,c in enumerate(polys[l//3]):S[t][i,j]+=x*c
    return [{r:v for r,v in f.items() if v} for f in S]

def low(k):
    ls=[]
    for s in expansions(k):
        order=min(sum(r) for r in s)
        ls.append({r:v for r,v in s.items() if sum(r)<=order+1})
    return ls

if __name__=="__main__":
    for k in range(7,20):
        p=71 if k in (15,16) else 59
        finite(k)
    def mul(n,f):return {r:n*v for r,v in f.items()}
    assert low(7)==[
        mul(729,{(7,0):2,(0,7):1}),
        mul(1701,{(6,0):13,(5,1):-12,(5,0):54,(0,6):-1}),
        mul(25515,{(4,0):11,(3,1):-8,(3,0):18}),
        mul(45927,{(2,0):9,(1,1):-4,(1,0):6}),
        mul(5103,{(1,0):8,(0,1):-5,(0,0):9})]
    assert low(8)==[
        mul(2187,{(8,0):2,(0,8):1}),
        mul(5832,{(7,0):15,(6,1):-14,(6,0):63,(0,7):-1}),
        mul(61236,{(5,0):26,(4,1):-20,(4,0):45}),
        mul(367416,{(3,0):11,(2,1):-6,(2,0):9}),
        mul(39366,{(1,0):36,(0,1):-8,(0,0):9}),
        mul(17496,{(1,0):1,(0,1):-1,(0,0):3})]
    assert low(10)==[
        mul(19683,{(10,0):2,(0,10):1}),
        mul(65610,{(9,0):19,(8,1):-18,(8,0):81,(0,9):-1}),
        mul(1180980,{(7,0):34,(6,1):-28,(6,0):63}),
        mul(74401740,{(5,0):3,(4,1):-2,(4,0):3}),
        mul(5314410,{(3,0):52,(2,1):-24,(2,0):27}),
        mul(1062882,{(1,0):55,(0,1):-10,(0,0):9}),
        mul(98415,{(1,0):22,(0,1):-16,(0,0):27})]
    print('all local expansions passed')
