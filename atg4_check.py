"""Rational certificates for the numerical consequences of atg4.md."""
from fractions import Fraction as F
from check import log_interval
if not __debug__:raise RuntimeError("assertions required")

def ln_bounds(x):
    x=F(x)
    if x<1:
        a,b=ln_bounds(1/x)
        return -b,-a
    if x>2:
        k=x.numerator.bit_length()-x.denominator.bit_length()-1
        if x>2**(k+1):k+=1
        a,b=log_interval(x/2**k);l,u=log_interval(2)
        return a+l*k,b+u*k
    return log_interval(x)
def lo(x):return ln_bounds(x)[0]
def hi(x):return ln_bounds(x)[1]
def certify(a,t,beta,c,jump,rho):
    assert a>1 and a&(a-1)==0 and 1<t<2
    l,h=ln_bounds(t)
    entropy=t*h/(t-1)+hi(1/(t-1))
    assert 3*hi(F(27,16))/6/a<l
    b3=(t-1)/(l/3-hi(F(27,16))/6/a)
    # lower bounds gamma > 0.576, pi > 3.141
    c3=hi(2)+a*((entropy-F('.576')-lo(F('3.141')))/2+h)
    assert b3<beta and b3*c3<c
    b2=(t-1)/(l/2-hi(F(4,3))/4/a)
    c2=hi(2)+hi(3)/4+max(0,a*(entropy-F('.576')-lo(F('6.282')))/4)
    w=F(4,3)*a*(t-1)
    # S>beta H+c implies both margins used in the short-row lemma.
    assert 2*beta/3>max(2,b2)
    assert 2*c/3>w+max(2*hi(2),a*(t-1),b2*c2)
    assert c/3>w+hi(2)
    # k>=jump, U>=37, min(x_i)<=U^rho for positive disjoint
    # 4-base relations of L1 coefficient norm < k.
    # H<=k log U+log k-log d, d<=k^4, x3 >=U/k^(1/k)
    z=(2*rho+2)*(jump-a+1)-beta*jump
    assert z>0 and (2*rho+2-beta)>0
    assert z*lo(37)>(17-3*beta)*hi(jump)+c
    assert (2*rho+2-beta)*lo(37)>(17-3*beta)/jump
    print(a,t,'S <=',beta,'H +',c,'; k >=',jump, 'rho',rho)
def constants():
    # H_n - log(n+1) < gamma. Machin formula and alternating bounds.
    assert sum(F(1,i) for i in range(1,501))-hi(501)>F('.576')
    assert 16*sum((-1)**i*F(1,5**(2*i+1)*(2*i+1)) for i in range(4))-F(4,239)>F('3.141')
    assert 1<lo(3)
if __name__=='__main__':
    constants()
    for row in [(16,F(6,5),'3.616',42,225,'.99'),
                (32,F(8,7),'3.420',89,500,'.875'),
                (64,F(11,10),'3.289',195,2000,'.72'),
                (128,F(15,14),'3.201',440,4200,'.67')]:
        a,t,b,c,j,r=row
        certify(a,t,F(b),F(c),j,F(r))
