r"""A 2-adic restriction on low-genus quadric sections of the Fermat quintic.

Let Q be a quadric over Q_2 and F=sum x_i^5. Scale Q primitively at 2.
Assume the geometric components of Q∩F in characteristic zero have sum of
normalization genera at most 1. Then either the reduction of Q is a pair
of planes (possibly repeated) both tangent to the reduced Fermat surface,
or Q itself is, up to permutation and scaling, among
 AD-BC,   AD-(B²+BC+C²),   A²+AD+D²-(B²+BC+C²).
These three sections have no geometrically integral component of degree
>=8. Thus for all three cases left by picard5.py the quadric reduces
to two tangent planes. This result does not exclude that last case.

1. Specialization. Every geometric component of the special intersection
has normalization genus <=1. Indeed over an extension all the components
of the generic fiber are defined. Take their smooth normalizations and
after further extension semistable models (mark points for low genus).
Resolve base points of the maps to projective space, by resolving the
graph on regular models or by successive point blowups. Every special
component is still rational or elliptic. Equivalently one can directly
use properness of stable maps. Images cover the special intersection:
it is a flat complete intersection since the two reductions have no
common factor. A dominant map of curves preserves the genus bound even
for inseparable maps, by factoring off Frobenius. In the plane case a
nontangent hyperplane section would be smooth of genus 6.

2. Lines in tangent planes. In characteristic 2 let x be a nonconstant
map from a smooth projective curve of genus <=1 to F=0, birational onto
its image, L=x*O(1). With z a local parameter and D_i the coefficient of
h^i after z -> z+h, the four signed minors of (x,D_1 x,D_2 x) are sections
of L^3 K^3 by triangular changes of frames and parameters. All three rows
are orthogonal to x^[4], since F=x^[4].x. Thus the minors are proportional
to x^[4]. Their common multiplier belongs to L^(-1) K^3 as the coordinates
have no common zero. This has negative degree, so D_2 x lies in the span
of the other two rows at the generic point.

If the reduced quadric is a cone choose coordinates (1,t,t²,u) on it;
D_2(t²)=(D_1 t)² forces D_1 t=0 and hence the generic tangent line
passes through the vertex. This is automatic on generators too.
Consequently all components lie in the hyperplane x^[4].vertex=0
(after taking fourth roots). More directly, every tangent line is
a generator, so every component through the general directions would
have to lie in that hyperplane. To see the contradiction also for
nonreduced sections, parametrize each generator by x=v+sw with v the
vertex and w a vector on a plane conic spanning a complementary plane.
For general w the hyperplane meets the generator in at most one point,
as the cone is not planar. If v is on F, a general generator has a
simple intersection there (the tangent plane cannot contain the cone)
and other points, impossible. If v is off F, a single intersection of
multiplicity five for general directions would give a full curve of
singular points of the intersection, since the tangent line of the
reduced component is the generator. But the Gauss planes of the cone
all pass through the vertex, and in this case x^[4].v=0 cuts a plane
conic away from v. Its parametrization is separable over the generator
parameter t. It cannot have D_1 t=0.

For a smooth quadric write local Segre coordinates (1,u,v,uv).
The same minors give (D_1 u)(D_1 v)=0. Thus the tangent to every curve
component is a ruling, contained in both tangent planes. The Fermat
tangent plane contains a ruling, hence lies on the dual quadric. Write
q for the mod-2 form, A for its polar matrix. Singularity of the section
requires Ax proportional to x^[4]. Only finitely many such points exist
(the equations x^[4]=Ax form a finite affine scheme after rescaling).
Thus the section is reduced. All its degree 10 lies in the quadric
q(A^-1 x)=0, by taking fourth roots in the dual quadric equation.
Bezout implies q(A^-1 x)=q(x) since q and A are over F_2. Equivalently
q(Ax)=q(x). Polarizing gives A²=1. In characteristic 2 equality of
quadratic forms can be checked on all binary vectors (evaluate at
basis vectors and their pair sums).

3. Singular lifts. The special singularities are exactly q(x)=0 with
Ax=m x^[4]. They are ordinary nodes: the polar of the quadratic term
on the tangent plane modulo the radial line is the nondegenerate
alternating form induced by A. As A²=1, these points lie in P³(F_16).
In the chart x_i=1 solve grad Q = m grad F for x and m. The Jacobian
mod 2 is invertible: a kernel element satisfies A dx=dm x^[4] with
dx_i=0, hence dx=(dm/m)x=0 and dm=0. Each singular lift is therefore
unique and unramified, and remains nodal by the quadratic term. A
generic singularity can only reduce to one of these points by properness.
For a lift through order d=2^n in the code we have F=Q=0 and the
gradient equality mod d. For a next quadric Q+dH the necessary condition
 (m F(x)-Q(x))/d = H(x) mod 2
is unaffected by a change x -> x+d dx, m -> m+d dm. After correcting
the gradient equation mod 2d, this also gives F=Q+dH=0 mod 2d by Euler
(5m F=2(Q+dH) and 3m a unit). This explains both the bit tests and
the linear correction in adj. All arithmetic uses (Z/2^16)[s]/(s^4+s+1);
the reduction polynomial has no linear or irreducible quadratic factor.
One unit coefficient of Q is fixed at 1 throughout. The code exhausts
all next digits, retaining branches that can have at least 15 nodes.
Indeed the arithmetic genus of a (2,5) complete intersection is 16.
The number of nodes is 16 - sum(genera) + number of components - 1.

4. Stopping criterion. Only three signed templates above remain plus
a fourth mod 4 branch which dies by mod 128. At the three exact templates
there are respectively at least 25,20,17 nodes. For the determinant
template, F on the Segre quadric factors as a product of two binary sums
of fifth powers. For the others write u=A+D, v=B+C, p=B²+BC+C². On
the quadric F=D(u,p)+D(v,p) where D(w,p)=w^5-5pw³+5p²w is unchanged
under p -> w²-p. Direct multiplication gives
   (u+v) product_{c²+c=1} [u²+cuv+v²-(4-c²)p].
For AD=p, each square bracket is a product of two linear forms on Q:
modulo its equation, (4-c²)(A-D)²+(cu+2v)² equals four times the bracket.
Thus there are five plane sections with at least five components and
total genus 0. For A²+AD+D²=p the factor u+v gives two lines; each
bracket cuts a (2,2) curve of arithmetic genus 1. There are at least
four components and sum of genera <=2 (on a smooth quadric each
integral (a,b) has genus <=(a-1)(b-1) for positive a,b).
Reduction was reduced, so all these generic sections are reduced as well.
This proves the claimed lower bounds for the templates. The mod-4 counts
are exactly these bounds, so every surviving node there lifts on the
template. If a different lift first differs by dH, H mod 2 nonzero with
the chosen unit coefficient zero, then only template nodes with H(x)=0
can survive. The last finite check bounds their number by 13,12,9
respectively, all below 15.
"""
import itertools
if not __debug__:raise RuntimeError("enable assertions")
def bits(n):return itertools.product(range(2),repeat=n)
def rank(A):
    A=[list(r) for r in A]
    i=0
    for j in range(len(A[0])):
        for k in range(i,len(A)):
            if A[k][j]:
                A[i],A[k]=A[k],A[i]
                for l in range(i+1,len(A)):
                    if A[l][j]:A[l]=[x^y for x,y in zip(A[l],A[i])]
                i+=1;break
    return i
N=2**16
class E(tuple):
    def __new__(cls,v):
        return tuple.__new__(cls,(z%N for z in v))
    def __add__(x,y):
        if isinstance(y,int):return E((x[0]+y,)+x[1:])
        return E(a+b for a,b in zip(x,y))
    __radd__=__add__
    def __neg__(x):return E(-a for a in x)
    def __sub__(x,y):return x+(-y)
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        if isinstance(y,int):return E(a*y for a in x)
        g=[0]*7
        for i,a in enumerate(x):
            for j,b in enumerate(y):
                g[i+j]+=a*b
        for i in (6,5,4):
            g[i-4]-=g[i]
            g[i-3]-=g[i]
        return E(g[:4])
    __rmul__=__mul__
    def __pow__(x,n):
        if n==0:return one
        if n==1:return x
        y=x**(n//2)
        return y*y*x if n%2 else y*y
    def red(x):return E(a%2 for a in x)
    def __repr__(x):return ''.join(map(str,x))
    def div(x,d):
        assert all(a%d==0 for a in x)
        return E(a//d for a in x)
one,zero=E((1,0,0,0)),E((0,0,0,0))
F16=[E(r) for r in bits(4)]
pairs=tuple(itertools.combinations_with_replacement(range(4),2))
def vals(y):
    return tuple(y[i]*y[j] for i,j in pairs)
def gram(q):
    return [[(q[pairs.index((min(i,j),max(i,j)))] if i!=j else 0) for j in range(4)] for i in range(4)]
def ev(x,q):return sum(a*b for a,b in zip(x,q))
def canonical(q):
    return min(tuple(q[pairs.index(tuple(sorted((s[i],s[j]))))] for i,j in pairs) for s in itertools.permutations(range(4)))
def compatible(q):
    A=gram(q)
    return all(ev(vals([ev(row,r)%2 for row in A]),q)%2==ev(vals(r),q)%2 for r in bits(4))
def nodes(q):
    A=gram(q)
    for n in range(4):
        for t in itertools.product(F16,repeat=n):
            x=(zero,)*(3-n)+(one,)+t
            m=(ev(A[3-n],x)).red()
            if m==zero:continue
            if any((a-ev(b,x).red()).red()!=zero for a,b in zip([m*z**4 for z in x],A)):continue
            if ev(vals(x),q).red()!=zero:continue
            yield x,m
def classes():
    return [q for q in bits(10) if rank(gram(q))==4 and canonical(q)==q and compatible(q)]
def grad(y,q):
    a=gram(q)
    return [ev(t,y)+2*y[i]*q[pairs.index((i,i))] for i,t in enumerate(a)]
def adj(pair,q,d):
    y,m,i=pair
    w=grad(y,q)
    err=[(5*m*x**4-j).div(d).red() for x,j in zip(y,w)]
    z=[j.red() for j in grad(err,q)]
    dm=(z[i]*m).red()
    z=[(u+z[i]*x).red() for u,x in zip(z,y)]
    Y=[u+d*j for u,j in zip(y,z)];M=m+d*dm
    assert Y[i]==one
    assert all((5*M*x**4-j).div(2*d) is not None for x,j in zip(Y,grad(Y,q)))
    return (Y,M,i)

templates=[
   (0,0,0,1,0,-1,0,0,0,0),
   (0,0,0,1,-1,-1,0,-1,0,0),
   (1,0,0,1,-1,-1,0,-1,0,1)]
def lift(q,V,d,found,extra):
    ns=[]
    for y,m,i in V:
        assert ev(vals(y),q).div(d) is not None
        assert sum(x**5 for x in y).div(d) is not None
        val=vals(y)
        c=(m*sum(x**5 for x in y)-ev(val,q)).div(d).red()
        ns.append((tuple(sum((val[j][r]&1)<<j for j in range(10)) for r in range(4)),c))
    def vanishes(j,vs,c):
        return all((j&v).bit_count()%2==z for v,z in zip(vs,c))
    for j in range(1024):
        if j>>q.index(1)&1:continue
        pv=[i for i,(vs,c) in enumerate(ns) if vanishes(j,vs,c)]
        if len(pv)<15:continue
        Q=tuple(z+d*((j>>i)&1) for i,z in enumerate(q))
        signed=tuple(y if y<d else y-2*d for y in Q)
        if signed in templates:
            assert d==2
            b=max(sum(vanishes(t,ns[i][0],zero) for i in pv)
                  for t in range(1,1024) if not t>>q.index(1)&1)
            found[templates.index(signed)]=(len(pv),b)
        else:
            assert d<64
            extra.append((d*2,len(pv)))
            lift(Q,[adj(V[i],Q,d) for i in pv],2*d,found,extra)
def check():
    found={};extra=[]
    qs=classes()
    assert len(qs)==5
    for q in qs:
        A=gram(q)
        assert all(ev(v,w)%2==int(i==j) for i,v in enumerate(A) for j,w in enumerate(A))
        V=[adj((y,m,y.index(one)),q,1) for y,m in nodes(q)]
        lift(q,V,2,found,extra)
    assert found=={0:(25,13),1:(20,12),2:(17,9)}
    assert extra==[(2**n,16) for n in range(2,7)]
    print("Templates (nodes, max retained after deviation):",found)
    print("Nontemplate branches (modulus, remaining nodes):",extra)
if __name__=="__main__":check()
