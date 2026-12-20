"""Verify the first-order obstruction for every d=k-1 >=4, independently of PARI.
The Laurent bounds for interpolation are given next to each computation."""
from math import comb
from fractions import Fraction as F
from quintic_check import Polynomial as P
from itertools import permutations
if not __debug__:raise RuntimeError("Run with assertions enabled")
W=P('w')
X=P('x')


def data(d):
    f=[None,F(8*d**4-34*d**2+8,1575*d**2),
       F(288*d**6-1256*d**4+424*d**2-32,23625*d**4),
       F(945792*d**8-4209952*d**6+1764192*d**4-230592*d**2+9472,27286875*d**6),
       F(38002176*d**10-172086144*d**8+83931904*d**6-14763264*d**4+1106304*d**2-30208,354729375*d**8)]
    g=[None,F(1728*d**4+2240*d**3-6224*d**2-8960*d-2752,1575*d**4),
       F(52992*d**6+94080*d**5-145664*d**4-349440*d**3-259904*d**2-107520*d-21248,23625*d**6),
       F(155851776*d**8+333527040*d**7-309455616*d**6-1155911680*d**5-1195771904*d**4-700564480*d**3-238393856*d**2-48885760*d-6969344,27286875*d**8)]
    u=[None,F(1408*d**4+1792*d**3-5088*d**2-7168*d-2176,315*d**6),
       F(367104*d**6+1377280*d**5+371072*d**4-4464640*d**3-7146368*d**2-4177920*d-846336,23625*d**8)]
    v=F(56832*d**4+71680*d**3-205696*d**2-286720*d-86528,1575*d**8)
    return f,g,u,v


def check_expansion(d):
    k=d+1
    c=F(d*d-1,3*d)
    alpha=F(d*d-4,30)
    gamma=F(8*(d-3)*(2*d+1),15*d*d)
    f,g,u,v=data(d)
    y=sum(f[j]*W**j for j in range(1,5))+X*sum(g[j]*W**j for j in range(1,4))
    y+=X**2*sum(u[j]*W**j for j in range(1,3))+v*W*X**3
    L=P(F(8,d*d))
    for it in range(6):
        h=W*L
        L=((F(4,d)+2*c*h)**2/2+X*L**2/2-W*L**2*(alpha+gamma*X+y)).truncate(5)
    h=(W*L).truncate(6)
    z=(h+h*h*(alpha+gamma*X+y)).truncate(6)
    r=F(4,d)+2*c*h
    def powers(a):
        t=[P(1)]
        for j in range(7):t.append((t[-1]*a).truncate(6))
        return t
    Z,R,H=powers(z),powers(r),powers(h*h*X)
    out=P(0)
    # i is power of 1/S from (1-1/S)^(k-2j).
    # l is number of r/S factors in (z+r/S)^j.
    for j in range(8):
        for i in range(8-j):
            for l in range(j+1):
                if (i+l)%2==0 or 2*j+i>k:continue
                a=F(comb(k,2*j)*comb(k-2*j,i)*(-1)**i*comb(j,l),k*2**j)
                out+=a*((Z[j-l]*R[l]).truncate(6)*H[(i+l-1)//2]).truncate(6)
    assert out==0, (d,out.terms)


def res(d):
    f,g,u,v=data(d)
    A=P('a')
    B=-(A*f[2]+g[1])  # f[1] times the actual B
    Q=A*(B*f[2]+f[1]*(A*f[3]+g[2]))+f[1]*u[1]
    R=A**2*(B*f[3]+f[1]*(A*f[4]+g[3]))+A*u[2]*f[1]-B*u[1]+v*f[1]
    def row(p,n,t):
        return [F(0)]*t+[p.coeff('a',i) for i in range(n,-1,-1)]+[F(0)]*(4-n-t)
    M=[row(Q,2,j) for j in range(3)]+[row(R,3,j) for j in range(2)]
    def term(perm):
        val=1
        for i,j in enumerate(perm):
            val*=M[i][j]
            if not val:return 0
            if sum(t>j for t in perm[:i])%2:val=-val
        return val
    return sum(map(term,permutations(range(5))))


if __name__=='__main__':
    # At total degree j in w,x every listed term of y has Laurent exponents
    # in [-2j,2] in d. Recursion gives h in [-2j,-2] for j>=1, hence
    # z in [-2j,-2], r in [-2j-1,0]. Each factor h²x obeys the same
    # lower bound -2j. After division by k, the binomial factors give
    # polynomials of degree <=13 (2j+i<=14). Thus every coefficient of
    # the equation through total degree 6 is Laurent in d in [-19,13].
    # The equation is divisible by h² after the constant and linear terms
    # cancel, and the coefficient of y after division is (1-d²)/6 != 0.
    for d in range(4,39):check_expansion(d)
    print("First four total degrees checked in the original equation.")
    # Each f,g,u,v is Laurent with powers between -8 and 2. Each entry in
    # the 5x5 Sylvester matrix is at most a product of two. d^80 res(d)
    # has degree <=100. Check the Newton expansion at d=4 by finite differences.
    vals=[d**80*res(d) for d in range(4,105)]
    sign=1 if vals[0]>0 else -1
    assert vals[0]
    nth=0
    while vals:
        assert sign*vals[0]>=0
        if vals[0]:last=nth
        vals=[b-a for a,b in zip(vals,vals[1:])]
        nth+=1
    # All binomial(d-4,i) are nonnegative for integers d>=4.
    print("Sylvester determinant sign",sign,"last nonzero forward difference",last)
