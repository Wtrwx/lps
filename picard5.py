r"""Fermat quintic. Geometrically integral curves defined over Q, degree <=9.

Theorem. Apart from the three rational lines and the residual conic in
T=A+B+C+D=0, every such curve of geometric genus <=1 has degree 8 or 9.
It is residual to one or two of the three lines in a quadric section or
to the conic in a quadric section. This says nothing about isolated points.

Input: Degtyarev, https://arxiv.org/abs/1305.3073 Theorem 1.2 (m=5).
The geometric Picard group is generated over Z by the 75 lines. It is
torsion free (Lefschetz and the exponential sequence) and has nondegenerate
intersection form by the Hodge index theorem. We give the finite steps
here with plain Python rational arithmetic. No rank or orbit-size guess.

For one of three ordered partitions ij|kl the line with labels r,s has
A_i=-ζ^r A_j and A_k=-ζ^s A_l for ζ primitive of order 5. Intersection
is -3 on the diagonal by adjunction, 1 at any intersection between
distinct lines, 0 otherwise. The 21 orbit sums span the rational
invariants. A nonsingular 10-by-10 minor B of their Gram matrix is used
as a basis, all other orbits are checked to lie in its integral span.
In particular for a rationally defined curve C, 4[C] is in this span
by summing the Galois conjugates of an integral expression in the lines.

Record n_o=C.l for one line in each orbit. Suppose C is not one of the
lines or the conic. Its intersections with all lines are nonnegative.
In each 5x5 table the row sums and column sums are exactly d=deg C, by
cutting with the planes A_i+ζ^r A_j=0 or A_k+ζ^s A_l=0. The 7 entries
in orbit order are thus a,b,b,u,v,w,d-b-u-v-w where a=d-4b. We need b>0:
otherwise the pencil (A_i+A_j)/(A_k+A_l) is constant, since the base
divisor on X is exactly the single line L=(0,0) of this partition.
The equality of subschemes follows by setting both linear forms to zero.
A constant ratio is rational. Values 0 and infinity give only lines, -1
gives T=0. For any other value ρ, the residual plane quartic has equation
ρ^5(5X^4+10X²Z²+Z^4)+(5Y^4+10Y²Z²+Z^4)=0 in scaled difference-and-sum
coordinates. It is smooth: at infinity this is immediate, and at Z=1
the critical values of 5X^4+10X²+1 are 1,-4. The only collision for
rational nonzero ρ has ρ=-1. Thus this fiber has genus 3.

For each d the first enumeration uses all 10 basis intersections,
solves for C and recovers the other 11 entries, without ordering
the three partitions. The second enumerates classes directly by the
negative definite form on H^perp, H the hyperplane. Integrality of the
coordinates, used only in the second enumeration, follows also from
the calculation below: in the first enumeration 4[C] integral already
forces [C] integral. The integrality is checked separately for every
candidate before any of the geometric tests. By adjunction C²>=-d-2.

Further tests.
 * T cuts the three lines and the conic, verified by factoring a sum
   of fifth powers at D=-A-B-C. All diagonal fifth-root rotations of
   that conic have nonnegative intersection with C. No such conic
   except the original descends to Q: its spanning plane has coefficients
   proportional to fifth roots, and their rational ratios must be 1.
 * Every permutation changing [C] gives a distinct curve and so the
   resulting intersection must be nonnegative. Every coordinate
   transposition τ whose action changes [C] satisfies
   C.τC>=d. In fact C intersected with its fixed plane is a subscheme
   of C∩τC of length d, also in the presence of singularities.
 * The only remaining negative classes have C²=-8, d=8, arithmetic
   genus 1, and a stabilizing transposition. Negative self-intersection
   implies that τ stabilizes the actual curve. It cannot fix it pointwise
   since the degree exceeds 5. On the normalization its fixed point
   count is <=4 by Riemann-Hurwitz. If C is singular, arithmetic genus 1
   allows only one double point with delta=1. Rather than ignoring
   that possibility, use the fixed scheme of τ on C. At a fixed smooth
   point the fixed scheme has length one. The fixed plane on X is a
   smooth plane quintic and locally the involution acts as (u,v)->(u,-v).
   For a singular C, the normalization is P^1, so at most two smooth
   fixed points. At the unique singular point the fixed scheme has
   length <=3 as shown below, also impossible for d=8.
 * In degree 9 one additional class is 3H-Q-O where Q is the conic
   and O consists of the four lines A=-ζ^i B, C=-ζ^(3i) D (i nonzero).
   Hence C+Q+O is cut by a cubic since restriction is surjective.
   The exact linear-system check below gives a unique cubic up to scale,
   A²C+B²D-AD²-BC², which also contains the i=0 line. This is impossible.
   The same applies in degree 8 to 3H-Q-O-L', for L' a rational line
   different from the i=0 line above.
 * Degree 5 leaves H. Smoothness is unnecessary: the normalization of
   any irreducible plane quintic section has genus >=2, as proved below.

Fixed length at the singular point in the negative case. An irreducible
curve of arithmetic genus 1 with a singularity has just one ordinary
node or ordinary cusp. A fixed singular point on the plane has local
equation f(u,v)=0 not divisible by v. Average f with its transform;
invariance of the ideal and nonzero restriction to v=0 ensure that
the average is a unit multiple of f. Thus take f even in v. At a
node its quadratic part is a nondegenerate diagonal, giving fixed
length 2. At a cusp, the double tangent cannot be u=0: the cubic term
on that tangent would have to be v³, which is forbidden. Hence f(u,0)
has order 3. Singularities off the plane do not contribute to its
intersection.

Plane sections. Let the plane have coefficients h_i. Any tangency
has coordinates proportional to fourth roots of h_i. If two or
more h_i vanish, the section is a smooth diagonal plane quintic or
a union of lines. If exactly one h_i vanishes the plane equation gives
z^5=f(x,y) for a binary quintic cut from a smooth three-variable
diagonal quintic by a line with three nonzero coefficients. No root
has multiplicity above two: a repeated root has three nonzero
coordinates and the Hessian restricted modulo the radial line to the
tangent plane is nondegenerate. Thus f has at least three distinct
roots. Each is totally ramified for the degree five cover of P^1,
which is integral since f has a simple root. Riemann--Hurwitz gives
genus at least two. This argument also applies in characteristic 7.
If all four coefficients are nonzero all tangencies are nodes:
the ambient Hessian is nonsingular and on the tangent hyperplane
its radical is exactly the radial line. Choose w_i=h_i^(5/4).
Tangencies are relations sum ε_i w_i=0, ε_i in μ_4, modulo simultaneous
scaling by μ_4. If there are at least five relations, fix any pair
of indices and look at the other two signs up to scaling. Two distinct
relations agree on those other signs. Subtracting shows that the ratio
of the chosen w's is, up to μ_4, 1, 1+i or its inverse, since every
nonzero difference of fourth roots is associated to 2 or 1+i.
This holds for every pair. After common scaling and absorption of units,
all w's are 1 or 1+i. The number of 1's must be even by reducing a
relation modulo 1+i in Z[i]. Thus the entries can be paired with equal
w's. Their h's within each pair differ by fifth roots, so the plane
contains a line of X. This contradicts irreducibility. At most four
nodes leave geometric genus >=6-4=2.
"""
from fractions import Fraction as F
from itertools import product,permutations,combinations
from functools import cache
from math import isqrt

if not __debug__: raise RuntimeError("enable assertions")
parts=((0,1,2,3),(0,2,1,3),(0,3,1,2))
ls=tuple(product(range(3),range(5),range(5)))
os=tuple((i,a,b) for i,a,b in ls if a==1 or (not a and b<=1))
idx=(0,1,3,4,5,7,11,12,14,18)
def orb(l):
    i,a,b=l
    return os.index((i,1,b*pow(a,-1,5)%5) if a else (i,0,int(bool(b))))
def conj(o):
    return tuple(l for l in ls if orb(l)==o)
O=tuple(conj(o) for o in range(21))
@cache
def ip(l,h):
    if l==h:return -3
    i,a,b=l;j,c,d=h
    if i==j:return int(a==c or b==d)
    # Combined relations form a 4-cycle. Consistency is the only test.
    rel={}
    for (i,r,s) in (l,h):
        x,y,z,w=parts[i]
        rel[x,y]=r;rel[z,w]=s
    for (x,y),u in list(rel.items()):rel[y,x]=-u
    for x,y,z in permutations((1,2,3)):
        if all(v in rel for v in ((0,x),(x,y),(y,z),(z,0))):
            return int((rel[0,x]+rel[x,y]+rel[y,z]+rel[z,0])%5==0)
    raise AssertionError
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def rref(A,n):
    a=[list(map(F,r)) for r in A]
    j=0
    for i in range(n):
        k=next((k for k in range(j,len(a)) if a[k][i]),None)
        if k is None:continue
        a[k],a[j]=a[j],a[k]
        p=a[j][i]
        a[j]=[x/p for x in a[j]]
        for k in range(len(a)):
            if k!=j and a[k][i]:
                b=a[k][i]
                a[k]=[x-b*y for x,y in zip(a[k],a[j])]
        j+=1
    return a,j
def inv(B):
    n=len(B)
    a,r=rref([list(row)+[int(i==j) for j in range(n)] for i,row in enumerate(B)],n)
    assert r==n
    return [row[n:] for row in a]
def imat(A):
    assert all(y==int(y) for x in A for y in x)
    return [tuple(map(int,x)) for x in A]
M=[[sum(ip(o,l) for l in h) for h in O] for o in os]
G=[[len(O[j])*v for v in row] for j,row in enumerate(M)]
B=[[G[i][j] for j in idx] for i in idx]
Bi=inv(B)
assert rref(G,21)[1]==10
reps=imat([[dot(b,[G[i][j] for i in idx]) for b in Bi] for j in range(21)])
Li=[tuple(M[o][i] for i in idx) for o in range(21)]
for j in range(21):
    assert [dot(w,reps[j]) for w in Li]==[r[j] for r in M]
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
HH=add(reps[0],reps[1])
DD=tuple(len(O[i]) for i in idx)
assert tuple(dot(row,HH) for row in B)==DD
def nvec(c):return tuple(dot(x,c) for x in Li)
def csq(c):return sum(x*dot(y,c) for x,y in zip(c,B))
def compose(a,b):
    if b==1:yield (a,);return
    for i in range(a+1):
        for z in compose(a-i,b-1):
            yield (i,)+z
def from_rows(d):
    co=imat([[20*t*DD[i] for i,t in enumerate(row)] for row in Bi])
    out=set()
    for b,c,e in product(range(1,d//4+1),repeat=3):
        if 2*(b+c+e)<d:continue
        for (u,v,w,_),(r,t),(q,) in product(compose(d-b,4),
            [(i,j) for i,j,_ in compose(d-c,3)],[(j,) for j in range(d-e+1)]):
            h=(d-4*b,b,u,v,w,d-4*c,r,t,d-4*e,q)
            a=tuple(dot(row,h) for row in co)
            if any(j%5 for j in a):continue   # 4[C] has integral coordinates
            assert all(j%20==0 for j in a)
            z=tuple(j//20 for j in a)
            if min(nvec(z))<0 or csq(z)<-d-2:continue
            out.add(z)
    return out
def from_norm(d):
    # Write C=(d/5)H + sum_{i>0}(C_i-d H_i/5)(b_i-D_i b_0).
    # The displayed form on the latter basis is negative definite.
    A=[[F(-B[i][j]+DD[i]*B[0][j]+DD[j]*B[i][0]-DD[i]*DD[j]*B[0][0])
        for j in range(1,10)] for i in range(1,10)]
    for i in range(9):
        assert A[i][i]>0
        for j in range(i+1,9):
            for k in range(i+1,9):
                A[j][k]-=A[i][k]*A[i][j]/A[i][i]
    x=[0]*9
    def loop(i,budget):
        if i<0:
            tail=tuple((u+d*h)//5 for u,h in zip(x,HH[1:]))
            c=(d-dot(tail,DD[1:]),)+tail
            assert csq(c)==(budget-25*(d+2))/25
            n=nvec(c)
            if min(n)>=0 and all(n[j]<d for j in (0,7,14)) and sum(n[j] for j in (0,7,14))<=d:yield c
            return
        a=A[i][i]
        t=dot(A[i][i+1:],x[i+1:])/a
        r=isqrt(int(budget*t.denominator**2/a))
        lo=-( (t.numerator+r)//t.denominator )
        hi=(r-t.numerator)//t.denominator
        for j in range(lo+(-lo-d*HH[i+1])%5,hi+1,5):
            x[i]=j
            yield from loop(i-1,budget-a*(j+t)**2)
    return set(loop(8,5*d*d+25*(d+2)))
def perm(l,s):
    i,x,y=l
    a,b,c,d=[s[j] for j in parts[i]]
    if min(c,d)==0:a,b,c,d,x,y=c,d,a,b,y,x
    if b==0:a,b,x=b,a,-x
    if c>d:c,d,y=d,c,-y
    return b-1,x%5,y%5
P=tuple(permutations(range(4)))
perms=tuple(tuple(orb(perm(o,s)) for o in os) for s in P)
trans=[m for s,m in zip(P,perms) if sum(i!=j for i,j in enumerate(s))==2]
def rotations(n):return {tuple(n[i] for i in m) for m in perms}
conics=[]
for k in product(range(5),repeat=3):
    v=(0,)+k
    conics.append(tuple(orb((j,(v[a]-v[b])%5,(v[c]-v[e])%5))
                for j,(a,b,c,e) in enumerate(parts)))
QQ=tuple(h-sum(reps[j][i] for j in (0,7,14)) for i,h in enumerate(HH))
def screen(d,c):
    n=nvec(c)
    if any(sum(n[i] for i in t)>d for t in conics):return False
    if any(m!=n and sum(x*m[j]*len(O[j]) for x,j in zip(c,idx))<0
           for m in rotations(n)):return False
    for t in trans:
        m=tuple(n[i] for i in t)
        if m!=n and sum(x*m[j]*len(O[j]) for x,j in zip(c,idx))<d:return False
        if m==n and csq(c)<0:
            assert (d,csq(c))==(8,-8)
            return False
    return True
def cubic():
    # Substitute all A=-ζ^i B, C=-ζ^(3i) D using the cyclotomic polynomial.
    # Cubics through Q have form T times a quadric plus (sum X_i²)
    # times a linear form. Include the condition at the rational line as
    # one further block of rows. Verify no increase of rank.
    def basis(e):return list(compose(e,4))
    rows=basis(3)
    polys=[{tuple(x+(j==i) for j,x in enumerate(u)):1 for i in range(4)} for u in basis(2)]
    polys+=[{tuple(x+2*(j==i) for j,x in enumerate(u)):1 for i in range(4)} for u in basis(1)]
    mat=[[f.get(r,0) for f in polys] for r in rows]
    assert rref(mat,14)[1]==13
    m=[]
    for z in range(4):
        for i in range(5):
            v=[(-1)**(a+c)*(a+b==z)*(1 if i==4 else
                int((a+3*c)%5==i)-int((a+3*c)%5==4)) for a,b,c,d in rows]
            m.append([dot(x,v) for x in zip(*mat)])
    assert rref([row for i,row in enumerate(m) if i%5!=4],14)[1]==12
    assert rref(m,14)[1]==12
def check():
    cubic()
    for d in range(1,10):
        x=from_rows(d)
        y=from_norm(d)
        assert x==y
        left=set()
        for c in x:
            if not screen(d,c):continue
            bad=sub(sub(add(add(HH,HH),HH),QQ),reps[5])
            if d==9 and nvec(c) in rotations(nvec(bad)):continue
            if d==8 and any(nvec(c) in rotations(nvec(sub(bad,reps[j]))) for j in (7,14)):continue
            left.add(min(rotations(nvec(c))))
        expect={5:{nvec(HH)},8:{min(rotations(nvec(sub(add(HH,HH),QQ)))),
                 min(rotations(nvec(sub(sub(add(HH,HH),reps[7]),reps[14]))))},
                 9:{min(rotations(nvec(sub(add(HH,HH),reps[0]))))}}
        assert left==expect.get(d,set()),(d,left)
        print('degree',d,'class counts',len(x),len(left))
if __name__=="__main__":check()
