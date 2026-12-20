r"""Proof and algebra checks for the three simultaneous pairings.

Let A,B,C,D be primitive nonzero signed integers with sum of fifth powers
zero and no opposite pair. Put T=A+B+C+D. T is nonzero by the factorization
below and positivity of the quadratic. Flip signs so T>0. For each partition
into two pairs, the pair sums have opposite signs (on each side the sum of
the fifth powers has the sign of the ordinary sum). Write their absolute
values as g_i*m_i, g_i*n_i with 0<m_i<n_i coprime, so g_i*(n_i-m_i)=T.

(1) g_1*g_2*g_3 divides T. Indeed set D'=-(A+B+C). Then
 A^5+B^5+C^5+D'^5 = -5(A+B)(A+C)(B+C)(A²+B²+C²+AB+AC+BC).
If a prime p divides at least two g_i, then all entries are units at p by
primitivity, and v_p(D^5-D'^5)=v_p(T)+v_p(5) by expansion. The product
on the right contains all three g_i. A prime dividing only one g_i is
already accounted for by g_i | T. This handles 2 and 5 too. In particular
D_*=den(((a-b)^2-(c-d)^2)/t) divides T/(g_1*g_2) for the two cross-pairings
in the positive 2+2 case, because T=2t and both cross differences contain
their respective g_i. If g_3 is the same-side pairing, the stronger bound
D_* | T/(g_1*g_2) still allows the factor g_3.

(2) R_i=(n_i+m_i)/(n_i-m_i)>1. By the Hadamard transform 4A/T,...,4D/T
are the four numbers 1 +/- x +/- y +/- z with three signs having fixed
product, where x,y,z are the R_i in any order. The product of signs must
be negative by positivity of the even terms of the fifth powers. Hence
 P=1+10s+5s²+20b-20xyz(3+s)=0, s=x²+y²+z², b=x²y²+y²z²+z²x².
Writing y=a/b0,z=c/d in lowest terms gives b0*d*x integral. Indeed
(b0*d)^4 P(w/(b0*d),y,z) has integral coefficients, leading coefficient
5 and all nonconstant coefficients divisible by 5. If w were nonintegral
only 5 could divide its denominator and the leading term alone would
have smallest valuation. In particular at least one of b0,d is divisible
by 5, by reducing the constant term modulo 5. Also x<4yz. For x>=4yz,
the terms 5x^4-20yz x^3 and (10+30(y²+z²))x²-20yz(3+y²+z²)x are both
nonnegative, and the constant term is positive. Thus primitive height
is bounded above by bd+4ac+ad+bc with b=b0.

(3) For each m/n grouping pairs gives (m/n)^5 f(U)=f(V) for rational
U,V equal to the within-pair differences divided by the pair sums, and
f(x)=5x^4+10x²+1. For odd p!=5 with p!=1 mod 5 an integral argument
cannot be a root mod p, since 2f(x)=(1+x)^5+(1-x)^5 and fifth powering
is bijective there. At p=2, f is odd on even inputs, or 16 mod 32 on
odd inputs. Thus away from p=5 and p=1 mod 5, all valuations of f are
multiples of four, including nonintegral inputs. Hence the corresponding
exponents in m,n are multiples of 4. At 3 if m,n are units, equality of
the valuations gives equal unit residues of f (1 for integral, 2 otherwise),
so m=n mod 3. At 5 the valuations of f are 0 and 1-4j (j>0), hence a
positive exponent in m or n is 0 or 3 mod 4.

(4) pair_search.cpp and pair_verify.cpp enumerate all pairs of these
m/n with n<=45000, allowing equality. For every prime 7<=p<=449 not
dividing b0*d the remaining coordinate x must be p-integral by (2).
Both programs filter only when there is no root in F_p. The first tests
the four fifth powers, the second the expanded quartic without even
using the extra restriction at 5. With 745529 fractions, both exhaust
277907117685 unordered pairs. Survivors: zero. Therefore at least TWO
of the three reduced denominators exceed 45000, regardless of the size
of the remaining denominator. Applies also to three versus one.

(5) Extra integrality for the analytic argument. For sorted 2+2 put
p0=(a-b)+(c-d), q0=(a-b)-(c-d), order g_1 to divide q0 and g_2 to
divide p0. Then g_i|T. Put d_i=T/g_i, so T|d_1*d_2 by (1).
u-v=2q0/T, u+v=2p0/T, S=2s/T in quintic.md. Thus d_1² Q,
25(d_1*d_2)² X, 250(d_1*d_2)² E are integers. The exact denominator
multiplier in positivity.py may use 250*d_1^(2j+2)*d_2² rather than
250*t^(2j+4). Taking instead d_1=den(q0/t), d_2=den(p0/t) works as well:
S=(a+b+c+d)/(2t) is the third R_i and the quartic argument gives
S*d_1*d_2 integral up to a fixed factor of 4 (use 1000 in place of 250
for the common multiplier). In particular R_0=E>0 for small H/s implies
 H >> s^(2/3)*(g_1*g_2/t)^(1/3),
by E << (H/s)^2 (H²/(st))² from the scale estimate. This last bound
alone follows from the denominator-refined Yi Yu estimate as well.
"""
from quintic_check import variables
if not __debug__:raise RuntimeError("Run with assertions enabled")


def identities():
    A,B,C=variables('A B C')
    assert (A**5+B**5+C**5-(A+B+C)**5 ==
            -5*(A+B)*(A+C)*(B+C)*(A*A+B*B+C*C+A*B+A*C+B*C))
    x,y,z=variables('x y z')
    S=x*x+y*y+z*z
    V=x*x*y*y+x*x*z*z+y*y*z*z
    P=1+10*S+5*S*S+20*V-20*x*y*z*(3+S)
    assert 4*P==sum((1+i*x+j*y-i*j*z)**5 for i in (1,-1) for j in (1,-1))
    s=y*y+z*z
    assert P==5*x**4-20*y*z*x**3+(10+30*s)*x*x-20*y*z*(3+s)*x+1+10*s+5*s*s+20*y*y*z*z
    assert all((5*a**4+10*a*a+1)%32==16 for a in range(1,32,2))
    # A smaller positive control. One pair survives through p=211, then fails.
    def test(p):
        m,n,u,v=2741,4061,1301,2096
        if ((n-m)*(v-u))%p==0:return True
        y=(m+n)*pow(n-m,-1,p)%p
        z=(u+v)*pow(v-u,-1,p)%p
        return any(sum((1+i*x+j*y-i*j*z)**5 for i in (1,-1) for j in (1,-1))%p==0
                   for x in range(p))
    primes=[p for p in range(7,450) if all(p%j for j in range(2,p))]
    first=next(p for p in primes if not test(p))
    assert first>211
    print("Pair identities passed. Control first excluded at",first)


if __name__=='__main__':
    identities()
