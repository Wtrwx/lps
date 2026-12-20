r"""Strict positivity of every Pade remainder and an improved uniform exponent.

In the notation of quintic.md and quintic-uniform.md the following improves (U):
  log(s/H) <= (3/2) sqrt(log s log t) + O((log s)^(2/3)).
Use only sections 1-4 of quintic.md and the coefficient bounds (14)-(16) of
quintic-uniform.md. No arithmetic geometry input or zero-remainder exception.

To verify G, set h=wL, Q=1/w in (7). Differentiate both equations in x
at zero, keeping Q fixed. Solving the two-by-two system gives at_G(b) below.
The determinant identity is checked in identities(), along with the rational
expressions below. The only possible pole of G on the closed b-domain from
quintic.md is b=1 at Q=4. It has size O(|Q-4|^(-1/4)), since
Q-4=(1-ell)^2/ell and 1-ell=(1-b)^2/(1+b)^2. The small arc integral still
vanishes, so G is the Cauchy transform of rho*dmu with rho=Im G/Im F.

On the upper lip of the slit put r=|b|. Then |1+b|²=4r,
2 Re b=4r-1-r², -Im b=(1-r)sqrt(-r²+6r-1)/2, and
Q=4-(1-r)^4/(4r²) increases from 0 to 4 as 3-2sqrt(2)<r<1.
Reduction modulo b²-(4r-1-r²)b+r² yields rho-37/2 and Im F/Im b as below.
Thus the squared L²(dmu) norm of rho-37/2 is the integral of
 N(r)^2*(1+r)*sqrt(-r²+6r-1)/(64000*pi*r^9*(4-r)*(r²-5r-5)^2)
where N is given by coeff in ascending order. integral() bounds it by .751:
numerator polynomial via the triangle inequality, remaining numerator
factors at right endpoints, each positive denominator factor at its lower
endpoint value, pi>3. The lower limit is greater than .17.

Taylor expansion of (7) at (w,x)=(0,0) gives
  E-XF-G = ((9/32)+O(w+x))/(QX),
because y(0,x)=0, L(0,x)=1/2+x/8+x²/16+..., and the first coefficient
in w is (.12+2.19x)L(0,x). Hence the right side is >=1/(4QX)
for sufficiently large Q,X. For each j take the integer-scaled P_j in
(15) with positive leading coefficient, so P=P_j(Q)>0 for Q>4 by the
root theorem for orthogonal polynomials (multiply by the product of
sign-change factors to see there are j simple roots inside the interval).
Put A=integral of P_j(xi)^2/(Q-xi) against mu. Orthogonality to
(P_j(Q)-P_j(xi))/(Q-xi) gives P_j(Q)F-B_j=A/P exactly.
Consequently Cauchy-Schwarz gives, uniformly in j,
  R_j >= (X+37/2)*A/P + P/(4QX) - sqrt(.751*A/(Q-4)) > 0.
The strict inequality follows by AM-GM on X*A/P + P/(4QX) when Q>17.
All large-Q,X thresholds are independent of j. No bound for the height of
the previous remainder or for a resultant is needed.

Write V=log s, T=log t, R=log Q, K=log X. Assume H/s tends to zero.
Up to bounded errors, K=2(V-T-R) and K>=R-4T, log(s/H)<=R/2+O(1).
If K<R/2 then R<=8T+O(1), while R<=V+O(1), sufficient. Otherwise
n=floor(K/R+1/2)>=1, X>=sqrt(Q), so the analytic branch applies.
Combine positivity with (16),(17) to get
  R <= (4n+8)T + O((n+1)^2),   V >= T+(n+3/2)R/2-O(1).
For c=4n+8 and d=(n+3/2)/2 one has c<=9(d+1/c) for n>=1.
Thus R² <= c*T*R+O(V²/R) <= 9*T*V+O(V²/R), using
T>=R/c-O(n+1), n+1=O(V/R), T<=V. This proves the assertion by the
cube estimate of quintic-uniform.md. For t<=s^delta and delta<4epsilon²/9,
H>s^(1-epsilon) for sufficiently large s.

Refinement: A=log den(q0/t), B=log den(p0/t) in pair_check.py, q0<=p0.
For n>=1 use the multiplier 1000*exp((2n+2)A+2B) instead in (17).
Then R <= (4n+4)A+4B+O((n+1)^2). For K<R/2 the same holds with
n=0 by E~m(.12m²+2.19)/S and m bounded below, so E<<X/Q.
In particular for bounded den(q0/t), R<=4B+O(V^(2/3)) when R>=V^(2/3),
and the estimate is automatic otherwise.
"""

from math import comb, isqrt
from fractions import Fraction as R
from quintic_check import Polynomial as P, variables
if not __debug__:raise RuntimeError("Run with assertions enabled")

# A rational function represented as numerator/denominator, without reduction.
class Rat:
    def __init__(self,num,den=1):
        self.n=P(num) if not isinstance(num,P) else num
        self.d=P(den) if not isinstance(den,P) else den
        assert self.d!=0
    def __add__(self,z):
        z=rat(z)
        return Rat(self.n*z.d+self.d*z.n,self.d*z.d)
    __radd__=__add__
    def __neg__(self):return Rat(-self.n,self.d)
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return (-self)+z
    def __mul__(self,z):
        z=rat(z)
        return Rat(self.n*z.n,self.d*z.d)
    __rmul__=__mul__
    def __pow__(self,k):return Rat(self.n**k,self.d**k)
    def __truediv__(self,z):
        z=rat(z)
        return Rat(self.n*z.d,self.d*z.n)
    def __eq__(self,z):
        z=rat(z)
        return self.n*z.d==z.n*self.d

def rat(x):return x if isinstance(x,Rat) else Rat(x)

def at_F(b):
    return 10*(1+b)/(5+b)**2-R(2,5)

def at_G(b):
    return (b-3)*b*(b**3+23*b**2+67*b+37)/(5*(b-1)*(b+1)**3*(b+5))

coeff=[25,-300,-1060,14980,-33409,19856,-4105,660,-100,-4,1]

def mod_quad(p):
    # b^2=(4r-1-r^2)b-r^2
    r=P('r')
    a,c=P(0),P(0)
    for i in reversed(range(1+max(sum(u=='b' for u in t) for t in p.terms))):
        d=sum((v*r**t.count('r') for t,v in p.terms.items() if t.count('b')==i),P(0))
        a,c=c+a*(4*r-1-r**2),d-a*r**2
    return a,c

def imag_coeff(z):
    a,c=mod_quad(z.n)
    b,d=mod_quad(z.d)
    r=P('r')
    return Rat(a*d-b*c,d*d+b*d*(4*r-1-r**2)+b*b*r**2)

def identities():
    b=Rat(P('b'))
    f=at_F(b)
    G=at_G(b)
    h=2*b*(1+b/5)/(1+b)
    q=(1+5*h/2)**2/(4*b)
    # Derivatives of both equations in h and y at x=0.
    a=1-3*h/10+(R(8,100)+f/5)*h**2
    c=-(R(12,100)+3*f/10)+2*(R(16,1000)+8*f/100+f*f/10)*h
    d=219*h/100-(R(809,1000)+46*f/100)*h**2
    e=-2*q*h**2
    g=5*(1+5*h/2)-2*q-4*q*h*(R(2,5)+f)
    k=6*q*h**2/10-q**2*h**2
    assert G*(a*g-c*e)==d*g-c*k
    # First coefficient in 1/Q, through second order in x.
    x=P('x')
    L=R(1,2)+x/8+x*x/16
    assert (2*L-x*L**2).truncate(2)==1
    assert ((R('.12')+R('2.19')*x)*L).truncate(2)==R('.06')+R('1.11')*x+R(9,32)*x*x
    r=Rat(P('r'))
    U=imag_coeff(f)
    assert U==5*(4-r)/(2*(r**2-5*r-5)**2)
    delta=imag_coeff(G)/U-R(37,2)
    N=sum(c*r**k for k,c in enumerate(coeff))
    assert delta==N/(200*r**3*(r-4)*(r-1)**2)
    jac=(1-r)**3*(1+r)/(2*r**3)
    assert delta**2*U*(1-r)*jac/2==N**2*(1+r)/(64000*r**9*(4-r)*(r*r-5*r-5)**2)
    print("Exact derivative, density ratio, integrand and 9/32 coefficient passed.")

def integral():
    K=100
    # On [i/K,(i+1)/K], expand N((i+x)/K) at x=0 and bound x^j by 1.
    total=R(0)
    assert (3*K-17)**2>8*K*K
    for i in range(17,K):
        B=sum(abs(sum(comb(k,j)*a*i**(k-j)*K**(10-k)
                      for k,a in enumerate(coeff) if k>=j)) for j in range(11))
        rational=R(B**2*(K+i+1),64000*(4*K-i-1)*i**9*(5*K*K+5*i*K-i*i)**2*K**7)
        root=isqrt(6*(i+1)*K-K*K-(i+1)**2)+1
        total+=rational*R(root,3*K*K)
    assert total<R(751,1000)<R(9,8)
    print("Integral upper bound < 751/1000 by 83 rational intervals.")
    # For n>=1, 4n+8 <=9*((n+3/2)/2+1/(4n+8)).
    n=P('n')
    assert (9*(n/2+R(3,4))-(4*n+8))*(4*n+8)+9==(n-1)*(2*n+1)

if __name__=='__main__':
    identities()
    integral()
