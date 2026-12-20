"""Rational checks for power-series positivity and the low order expansion for general k."""
from math import comb
from fractions import Fraction as F
from quintic_check import Polynomial as P
if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def odd(n):
    # Coefficients of x^(2i) after averaging the terms indexed by ±x.
    def averaged(linear,coeff):
        return [sum(F(a*comb(n,2*i-j)*2**(2*i-j)*linear**(n-2*i+j))
                    for j,a in enumerate(coeff) if 0<=2*i-j<=n)
                for i in range((n+3)//2+1)]
    V=averaged(3,[1,-4,5,-2])
    if n<9:
        V=[a+b for a,b in zip(V,averaged(1,[-11,12,5,-6]))]
    p=F(314159,100000) if n>1 else F(314160,100000)
    a,b=((11-3**n,1+3**n) if n<9 else (-3**n,3**n))
    U=[1,-p*p/2,p**4/24]
    if n==1:U.append(-p**6/720)
    V.extend([F(0)]*(len(U)+1-len(V)))
    for i,v in enumerate(U):
        V[i]+=a*v
        V[i+1]+=b*v
    assert V[0]==0
    lb=(V[1]+sum(min(F(0),V[i])/16**(i-1) for i in range(2,len(V))))/3**n
    assert lb>0
    if n==9:assert lb>F(19,10)
    print('n',n,'coefficient lower bound in units of 3^n x^2',lb.numerator*1000//lb.denominator,'/1000')


def main():
    def arctan_bounds(x):
        s=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(9))
        return s-x**19/19,s
    a,b=arctan_bounds(F(1,5))
    c,d=arctan_bounds(F(1,239))
    assert F(314159,100000)<16*a-4*d<16*b-4*c<F(314160,100000)
    for n in [1,3,5,7,9]:
        odd(n)
    assert F(64,15)+F(16,3)<12
    assert F(55,3**9)+F(176,9)*36/2**9<F(3,2)
    # Verify low-degree identities at 20 values of d. All denominators
    # clear with d^3; resulting coefficients have degree at most 12 in d.
    h=P('h')
    x=P('x')
    for d in range(4,24):
        k=d+1
        c=F(d*d-1,3*d)
        alpha=F(d*d-4,30)
        gamma=F(8*(d-3)*(2*d+1),15*d*d)
        beta=F((d*d-4)*(4*d*d-1),6300)
        delta=F((d*d-4)*(2*d+1)*(106*d+87),1575*d*d)
        r=F(4,d)+2*c*h
        # Coefficients through h^3 after T^2=h^2*x. z=Z/S².
        z=h+(alpha+gamma*x)*h**2+(beta+delta*x)*h**3
        out=P(0)
        for j in range(min(4,k//2)+1):
            for i in range(min(4,k-2*j)+1):
                for l in range(j+1):
                    if (i+l)%2==0 or i+l>3 or j+i>4:continue
                    v=F(comb(k,2*j)*comb(k-2*j,i)*(-1)**i*comb(j,l),k*2**j)
                    out+=v*z**(j-l)*r**l*h**(i+l-1)*x**((i+l-1)//2)
        assert not {u:v for u,v in out.terms.items() if u.count('h')<=3}
        assert (1-F(1,d))*(F(d*d,2)-d*c)-c==F((d-1)*(d-2),6)
    print("Inverse expansion and trace passed.")


if __name__=='__main__':
    main()
