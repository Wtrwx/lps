r"""Continuation of quadric2.py for the three residual systems of picard5.py.

Suppose the residual degree 8 or 9 curve C is geometrically integral of
genus <=1. The two tangent planes to which its quadric reduces at 2 must
meet along a line ON the Hermitian surface or coincide. In particular
the two degree 8 systems have only reductions T*U with U=T or U the sum
of a pair of coordinates. Here T is the sum of the four coordinates.

Argument. A plane with normal p over F_4 is tangent to sum X_i^5=0
exactly when sum p_i=0. Its center is p itself and the section is a star
of five lines (expand at p using the fourth power map). For distinct
planes with p.p' nonzero their common line meets the surface in five
transverse intersections, one for each direction at either center.

In the split case of distinct nonorthogonal centers, permute the
coordinates so that the planes are U=A+B and V=A+C. Indeed T is
orthogonal to all centers. T cuts three rational lines and the conic
of picard5.py, which reduces to two conjugate lines through (1:1:1:1).
The common line of U,V is not on X, so a rational line removed in
characteristic zero must reduce to one of the two T-lines of these
stars. The conic cannot be removed in this case. Arrange that the line
U=T=0 is removed. The second removed line, if any, must be V=T=0.
In the nonsplit case conjugate planes would both have to contain
a rational line if one were removed. Thus only the residual to the
conic is possible. By the finite check below the nonsplit case is,
after a permutation, the reduction of e2-T(B+C+D) where e2 is the
sum of the six pair products. The two planes are U=B+ωC+ω²D and
V=B+ω²C+ωD for ω a primitive cube root. Again one direction toward
(1:1:1:1) is removed from each star. The other four common points in
both cases form a Frobenius orbit of length four: their coordinates
are (1,1,1,z) or (z,1,1,1), z a nontrivial fifth root of unity.

We show that the four intersections left between the stars are all
smoothed, and on enlarging each center the four directions attach to
one component on the first side and to at most two on the second.
This forces genus at least two. Here are the local details.

Smoothing of the four intersections. In the split case choose integral
coordinates U,V,T,A. The quadric is in (U,T) since that line is removed.
Write it U V' + T H with V'=V mod 2 and H=0 mod 2 linear. Use V' instead
of V and subtract multiples to remove U,V' from H, i.e. write the quadric
exactly as U'V''+T H0(T,A) where U'=U, V''=V mod 2, or U'=U mod 2
if absorbing a multiple of V'. Here H0 is nonzero, else the quadric
splits in characteristic zero. At each of the four points T is a unit
and the primitive part of H0 does not vanish since A/T has degree four
over F_2. On X, U',V'' give local parameters by transversality. Thus the
completed equation is uv=2^m times a unit, m>0.
In the nonsplit case the quadric is e2-T(B+C+D)+2T l, l integral linear.
Writing s=B+C+D gives e2-Ts=-(UV+2s²)/3. At the four points s=1 mod 2.
The smoothing term after division by 2 reduces there to 1+(z+1)(az+b),
a nonzero polynomial of degree <=2 over F_2. Again we have the same
smoothing.

Center calculation in the split case. At the U-center take A=1, B=-1+b,
x=C, y=D. On X, b=-(x^5+y^5) times a unit whose value is -1/5 after
including the minus sign. Also T=(x+y) times a unit. Separating the
terms divisible by U, the quadric reads U V' + T H(A,C,D).
After removing the line x+y=0 the local equation is
   Φ(x,y)*unit + H(1,x,y)=0,  Φ=(x^5+y^5)/(x+y).
The affine polynomial H is nonzero and even. If V also loses a line,
the argument there is the same. If not, write the quadric V U' + R(A,B,D)
instead, with R even, nonzero and quadratic. At the V-center the local
equation is (x^5+y^5)*unit + R(1,x,y)=0 where x=B,y=D.
For a local equation F_n(x,y)*unit + lower terms, the scale is
   r=min v_2(c_ij)/(n-i-j)>0
over the nonzero lower coefficients. Divide x,y by an element of
valuation r and the equation by its nth power. This gives a reduced
plane curve in the special fiber with leading homogeneous form F_n
and at least one lower term. Use a suitable root of 2 so the scaled
coefficients here are binary. Every factor has a nonempty subset
of the n distinct directions at infinity, each of multiplicity one.

For n=4 the scaled quartic is geometrically integral. In coordinates
u=x+y, w=y it is w^4+u³w+u^4+a u+b w+c, with a,b in F_2, c allowed
in F_4. If the linear term vanishes, irreducibility follows by writing
the homogeneous equation as a fourth power equal to the squarefree
binary quartic. Otherwise an affine singularity would require
u³=b and u²w=a. If b=0 this is impossible; for b=1 write w=a u.
Then the quartic form at that point equals u^4 and the linear form
vanishes, so only one point can qualify. The mixed partial u² is a
unit there, so this point is an ordinary node. There is no singularity
at infinity. A reducible quartic with distinct directions requires
at least three units of intersection multiplicity, impossible.
For n=5 Frobenius permutes the four directions of interest transitively.
If they lie on more than two distinct components, those four components
are permuted transitively, all of the same degree. Thus all factors
are lines. But a product of five lines with these distinct directions
and zero term of degree four has all five intercepts zero (evaluate
the degree-four term on each direction), contradicting the nonzero
lower term.

Nonsplit centers. Use T,s,U,V as integral coordinates over Z_2[ω].
The quadric is UV+2s²=T(l_T T+l_s s+l_U U+l_V V) with the four
coefficients even and l_U,l_V conjugate. At V=1 solve it for U:
 U=-2s²+T h,  h=(l_T T+l_s s+l_V-2l_U s²)/(1-T l_U).
Now 81 F is
 81(T-s)^5+s^5+20s³ U V+10s²(U³+V³)+30s U² V²+5(U^4 V+U V^4).
At U=-2s² this is 81((T-s)^5+s^5). Thus, after dividing out T for the
removed conic, we have 81Φ(T-s,s) plus h times a unit with constant 5.
If all coefficients vanish the section splits by the displayed identity.
Otherwise after the scaling for n=4, the s² term of h does not contribute,
as l_U,l_V have equal valuation; the linear coefficients are binary.
The same quartic argument works at both centers.

Justification of the genus count. Pass to a finite extension to make
the scales integral. In a blowup at a center with ideal (x,y,π^r),
where π^r denotes the scale, the scaled affine chart is the one above.
Near any direction at infinity use x=z,y=z w,π^r=z h (interchange x,y
if necessary). After division by z^n the derivative in w is a unit by
the simple root condition. The completed local model is therefore
zh=π^r. Each outer line is attached through such an ordinary smoothing
to its component in the scaled chart. All asserted components are
generically reduced. These computations may be made on the smooth
quadric chart instead of the surface in the nonsplit calculation.
The four cross intersections also have this local form up to a unit.
On a regular semistable model dominating these charts the paths through
these ordinary smoothings persist, with edges possibly subdivided.
For instance start with semistable reduction of the normalization and
resolve the rational map to the charts by point blowups. Equivalently,
ordinary smoothings uv=π^e resolve by a chain of rational components,
and a reduction of a curve with these marked annuli keeps their paths.
After contracting each path through the two outer lines, there are
four edges joining one vertex to at most two vertices. This subgraph
has first Betti number >=2, greater than the allowed genus.

Finally the residual-to-two-lines quadric has form α(A+B)(A+C)+T l and
the residual-to-conic one α e2+T l. Normalize all coefficients primitively.
The finite check enumerates all these reductions and all plane pairs
over F_4. When α is even the reduced quadric is T times a plane.
"""
from itertools import product,combinations_with_replacement
if not __debug__:raise RuntimeError("enable assertions")

# F4 with ω²=ω+1. Binary digits are coefficients of 1 and ω.
def times(x,y):
    a,b=x%2,x//2
    c,d=y%2,y//2
    return ((a*c+b*d)%2)+2*((a*d+b*c+b*d)%2)
def dot(x,y):
    t=0
    for i,j in zip(x,y):t^=times(i,j)
    return t
def coeff(x,y):
    return tuple(times(x[i],y[j])^(times(x[j],y[i]) if i!=j else 0)
        for i,j in combinations_with_replacement(range(4),2))
def norm(u):
    c=next(i for i in u if i)
    return tuple(times(v,times(c,c)) for v in u)
def check():
    p=[u for u in product(range(4),repeat=4) if any(u) and norm(u)==u and dot(u,(1,)*4)==0]
    assert len(p)==21
    q={}
    for u,v in combinations_with_replacement(p,2):
        h=norm(coeff(u,v))
        if max(h)<2:q[h]=(u,v)
    e2=tuple(int(i!=j) for i,j in combinations_with_replacement(range(4),2))
    pair=coeff((1,1,0,0),(1,0,1,0))
    for h in (e2,pair):
        res=[]
        for l in product(range(2),repeat=4):
            k=tuple(i^j for i,j in zip(h,coeff((1,)*4,l)))
            if k in q:
                u,v=q[k]
                assert dot(u,v)!=0
                if h==e2:
                    assert sum(l)==3 and max(u)>1
                else:
                    assert max(u)==max(v)==1 and sum(u)==sum(v)==2
                res.append(l)
        assert len(res)==4
    print("Two residual systems: all eight unit-coefficient pairs have nonorthogonal centers.")
if __name__=="__main__":check()
