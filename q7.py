r"""Exact checks used for the residual quadrics on the Fermat quintic.
Use Python 3.12 with sympy and python-flint and a C++17 compiler.
All rings in the finite checks have characteristic 7. See q7proof.md.
"""
from itertools import product, combinations, combinations_with_replacement, permutations
from math import prod, factorial
from functools import cache
from collections import Counter
from pathlib import Path
import tempfile
import subprocess
from flint import nmod_mat
import sympy as s
if not __debug__:raise RuntimeError("assertions required")
p=7
A,B,C,D=var=s.symbols("A B C D")
I=tuple(combinations_with_replacement(range(4),2))
F=sum(x**5 for x in var)
T=sum(var)
X=A+B
Y=A+C
W=C+D
e2=sum(x*y for x,y in combinations(var,2))
M=5*(B+C)
E=s.cancel((F-M*X*Y*e2)/T)
assert (F-M*X*Y*e2-E*T).expand()==0
templates=(A*D-B*C,A*D-B**2-B*C-C**2,A**2+A*D+D**2-B**2-B*C-C**2)
def norm(v):
    k=pow(next(x for x in v if x%p),-1,p)
    return tuple((k*x)%p for x in v)
def points(n):
    for i in range(n):
        for t in product(range(p),repeat=n-i-1):
            yield (0,)*i+(1,)+t
def product_of_planes(u,v):
    return norm([u[i]*v[j]+(i!=j)*u[j]*v[i] for i,j in I])
def canon(v):
    return min(norm(w) for w in permutations(v))
def quad(f):
    a=s.Poly(f,*var,domain='ZZ')
    return norm([int(a.coeff_monomial(var[i]*var[j])) for i,j in I])
def mod(f):
    return s.Poly(f,*var,modulus=p).as_expr()
def poly(q):
    return sum(a*var[i]*var[j] for a,(i,j) in zip(q,I))
@cache
def mons(n,d):
    if d<0:return []
    if n==1:return [(d,)]
    return [(i,)+v for i in range(d+1) for v in mons(n-1,d-i)]
def graded(d,polys):
    idx={u:i for i,u in enumerate(mons(4,d))}
    n=len(idx)
    rows=[]
    for f in polys:
        t=s.Poly(f,*var,modulus=7)
        if t.is_zero:continue
        data=[(u,int(c)%p) for u,c in t.terms()]
        assert t.is_homogeneous
        for w in mons(4,d-t.total_degree()):
            row=[0]*n
            for u,c in data:row[idx[tuple(i+j for i,j in zip(u,w))]]=c
            rows.extend(row)
    return n-nmod_mat(len(rows)//n,n,rows,p).rank()
def minors(f,g):
    fr=[f.diff(x) for x in var]
    gr=[g.diff(x) for x in var]
    return [fr[i]*gr[j]-fr[j]*gr[i] for i,j in combinations(range(4),2)]
def residual(t,q):
    Q=poly(q)
    if t==3:
        a=Q.subs({A:A-B,C:C-D}).expand()
        g=mod(((a-a.subs(A,0))/A).expand().subs({A:A+B,C:C+D}))
        h=mod(((a.subs(A,0)-a.subs({A:0,C:0}))/C).expand().subs(C,C+D))
        assert not mod(Q-X*g-W*h)
        R=mod(g*s.cancel((C**5+D**5)/W)-h*s.cancel((A**5+B**5)/X))
        return [Q,F,R]+minors(Q,F)+minors(Q,R)+minors(F,R)
    f,m=(X*Y,M*e2) if t==1 else (e2,M*X*Y)
    h=next(j for j in range(1,p) if not mod((Q-j*f).subs(D,-A-B-C)))
    L=mod((mod((pow(h,-1,p)*Q-f).subs(D,D-A-B-C))/D).expand().subs(D,T))
    assert not mod(Q-h*(f+T*L))
    r=mod(E-L*m)
    return [Q,r]+minors(Q,r)

def plane_h(d,f):
    # f is a list of (i,j,c) for c*u^i*v^j*w^(d-i-j)
    m=3*(d-2)+1
    idx={(x,y):i for i,(x,y,z) in enumerate(mons(3,m))}
    n=len(idx);rows=[]
    for k in range(3):
        for x,y,z in mons(3,m-d+1):
            r=[0]*n
            for i,j,c in f:
                a=(i,j,d-i-j)[k]
                if a:
                    e=idx[x+i-(k==0),y+j-(k==1)]
                    r[e]=(r[e]+a*c)%p
            rows.extend(r)
    return n-nmod_mat(len(rows)//n,n,rows,p).rank()

def planes_test():
    ts={canon(v) for v in points(4) if all(v)}
    good={}
    for v in ts:
        a,b,c=(x*pow(v[-1],-1,p)%p for x in v[:3])
        h=plane_h(5,[(i,j,int(max(i,j,k)==5)-120*a**i*b**j*c**k//
             (factorial(i)*factorial(j)*factorial(k))) for i,j,k in mons(3,5)])
        if h>=5:good[v]=h
    assert good=={(1,1,1,1):9,(1,1,3,3):6}
    print("All coefficients nonzero, plane dimensions >=5:",good)
def star_test():
    phi=[(4,0,1),(2,2,10),(0,4,5)]
    f=[(i+1,j,c) for i,j,c in phi]
    g=[(i+1,j,c) for i,j,c in f]
    worst=[0]*4
    for a,b,c in product(range(p),repeat=3):
        low=[(1,0,a),(0,1,b),(0,0,c)]
        if a or b or c:
            for k,q in enumerate([phi,f,phi+f]):
                n=plane_h(4 if k==0 else 5,q+low)
                if k==2 and n>=5:
                    assert (a,b,c,n) in ((4,0,4,6),(6,0,6,5))
                    continue
                worst[k]=max(worst[k],n)
        for e in range(1,p):
            n=plane_h(6,g+[(2,0,a),(1,1,b),(1,0,c),(0,0,e)])
            worst[3]=max(worst[3],n)
    assert worst==[2,4,4,9]
    print("Star tests, max graded dimensions outside stated exception:",worst)

def node_algebra(q,size):
    jac=[F,q]+minors(F,q)
    assert s.groebner([f.subs(A,0) for f in jac],B,C,D,modulus=p).is_zero_dimensional
    v=(B,C,D)
    b=s.groebner([f.subs(A,1) for f in jac],*v,modulus=p,order='grevlex')
    assert b.is_zero_dimensional
    ex=[t.LM(order=b.order).exponents for t in b.polys]
    basis=[]
    for d in range(size+1):
        tmp=[w for w in mons(3,d) if not any(all(i>=j for i,j in zip(w,t)) for t in ex)]
        if not tmp:break
        basis.extend(tmp)
    assert len(basis)==size
    def mat(f):
        Z=[]
        for w in basis:
            term=prod(x**j for x,j in zip(v,w))
            rep=b.reduce((term*f.subs(A,1)).expand())[1]
            y=s.Poly(rep,*v,modulus=p).as_dict()
            Z.extend(int(y.get(t,0))%p for t in basis)
        return nmod_mat(size,size,Z,p)
    mb=[mat(x) for x in v]
    frob=[]
    for w in basis:
        row=nmod_mat(1,size,[1]+[0]*(size-1),p)
        for m,j in zip(mb,w):
            if j:row=row*(m**(j*p))
        frob.extend(row.entries())
    assert nmod_mat(size,size,frob,p).rank()==size
    return [mat(var[i]*var[j]) for i,j in I]
def node_test():
    for t,(q,n) in enumerate(zip(templates,(25,20,17))):
        ms=node_algebra(q,n)
        def mul(u):
            return sum((int(c%p)*m for c,m in zip(u,ms)),nmod_mat(n,n,p))
        assert not mul(quad(q)).rank()
        # q is not T times a linear form.
        N=max(n-mul(product_of_planes((1,1,1,1),l)).rank() for l in points(4))
        assert N<(16 if t==1 else 17)
        print("Nodal quadric",q,"nodes",n,"max surviving T*l",N)
        if t!=1:
            # The third template contains X=W=0, as does the first.
            assert not q.subs({A:-B,C:-D}).expand()
            forms=[quad(X*z) for z in var]+[quad(W*z) for z in var[1:]]
            # Pass to a basis modulo q by using any nonzero coordinate of q.
            j=next(i for i,a in enumerate(quad(q)) if a)
            forms=[tuple((x-v[j]*y)%p for x,y in zip(v,quad(q))) for v in forms]
            ind=nmod_mat([list(v) for v in forms],p).transpose().rref()[0]
            piv=[next(j for j in range(7) if ind[i,j]) for i in range(6)]
            ms0=[mul(forms[j]) for j in piv]
            z=nmod_mat(n,n,p)
            N=max(n-sum((k*m for k,m in zip(r,ms0) if k),z).rank() for r in points(6))
            assert N<16
            print("Max surviving degree 9:",N)

def enumerate7(exe,t):
    planes=list(points(4))
    plane_pair={product_of_planes(u,v):(u,v) for u,v in combinations_with_replacement(planes,2)}
    types={(0,0,1,1):'U',(1,1,1,1):'T',(1,1,3,3):'E'}
    cases=Counter()
    small=Counter()
    # What is fixed over the integers matters when recognizing a lift.
    allowed=[s for s in permutations(range(4)) if (t==2 or
        (t==1 and s[0]+s[3]==3) or (t==3 and s[0]//2==s[1]//2))]
    labels={}
    for i,Q in enumerate(templates):
        for perm in allowed:
            key=quad(Q.xreplace({var[k]:var[j] for k,j in enumerate(perm)}))
            labels[key]=i
    for l in subprocess.check_output([str(exe),str(t)],text=True).splitlines():
        n,i,*w=map(int,l.split())
        q=tuple(w)
        if q in plane_pair:
            u,v=plane_pair[q]
            if canon(u) not in types or canon(v) not in types:
                small["excluded plane"]+=1
                continue
            a,b=sorted((types[canon(u)],types[canon(v)]))
            cases[a+b]+=1
            if t in (1,2) and not i and 'T' not in (a,b):
                assert t==1
                # Different lines on T. Each removed once.
                assert (u[0]==u[1] and u[2]==u[3])!=(v[0]==v[1] and v[2]==v[3])
                assert (u[0]==u[2] and u[1]==u[3])!=(v[0]==v[2] and v[1]==v[3])
            continue
        if q in labels:
            small['template '+str(labels[q])]+=1
            continue
        if t==3 and q[0]==q[4] and q[1]==2*q[0]%7 and q[7]==q[9] and q[8]==2*q[7]%7 and q[2]==q[3]==q[5]==q[6]:
            small['nonsplit pencil']+=1
            continue
        if t==2 and any(q==quad(e2-(T-a)*T) for a in var):
            small['cone']+=1
            continue
        h=graded(10 if t!=3 else 11,residual(t,q))
        assert h==([6,6,11][t-1])
        if t==3:
            assert not mod(poly(q).subs({A:-C,B:-D})) or not mod(poly(q).subs({A:-D,B:-C}))
        small["residual test"]+=1
    print("System",t,cases,small)
    assert [sum(cases.values()),sum(small.values())]==[[8,24],[3,14],[15,186]][t-1]
    assert small['residual test']==1

def plane_double_test():
    # Counts guaranteed edges over T, the last three vertex counts
    # correspond to Y,Z,K.  Work only with simple nonzero roots over
    # each node. If T has been translated by a larger multiple of X, the
    # roots over nodes off X=0 need only be simple.
    def cover(x,y,c,d,shift):
        if not c and not d:return (1+shift)*int(bool(x or y))
        return 1+int((d*d-4*x*y*d+4*c*y*y)%7==0)
    def pair(x,y,c,d,shift): # two conjugate K nodes
        if not shift and not c and not d:return 2*int(bool(x or y))
        return 4*int(bool((x*x-y*y-c)%7 or (2*x*y-d)%7))
    for shift in (False,True):
        n=special=0
        for x,a,b,c,d,e in product(range(7),repeat=6):
            if shift and x:continue
            if not shift and not (c or d or e):continue  # b_val > 2*a_val
            if not (a or b or d or e) and c==x*x%7:continue
            n+=1
            # z^2 + (x X+a Y+b Z) z + X(c X+d Y+e Z)/4
            vertices=[int(bool(a or b)),cover(x,b,c,e,shift),cover(x,a,c,d,shift),2]
            t= [int(bool(b)),int(bool(a)),2*int(bool(a or b)),
                2*int(bool((x*x-c)%7)) if shift or c else int(bool(x)),
                pair(x,b,c,e,shift),pair(x,a,c,d,shift)]
            pairs=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
            if any(sum(t[i] for i,(j,k) in enumerate(pairs) if m>>j&1 and m>>k&1)>
                   sum(vertices[i] for i in range(4) if m>>i&1) for m in (15,11,13,14,7,9,10,12,5,6,3)):
                continue
            # Δ restricts to 2ab YZ on K. The four simple branch points
            # give a component of genus one, and at least one cycle.
            assert not shift and x and not c and d==2*x*a%7 and e==2*x*b%7
            assert x*x%7==a*a%7==b*b%7
            assert sum(t)>=sum(vertices)
            special+=1
        print("Double T, shifted" if shift else "Double T, unshifted", n,special)

if __name__=='__main__':
    import sys
    if not sys.argv[1:] or "double" in sys.argv:plane_double_test()
    if not sys.argv[1:] or "node" in sys.argv:node_test()
    if not sys.argv[1:] or "star" in sys.argv:planes_test();star_test()
    if not sys.argv[1:] or "list" in sys.argv:
        with tempfile.TemporaryDirectory() as d:
            exe=Path(d)/'q7rank'
            subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_name('q7rank.cpp')),'-o',str(exe)],check=True)
            sig=list(map(int,subprocess.check_output([str(exe),"4"],text=True).split()))
            assert sig==[10210,45,9,4,7,37,36]
            print("Higher star tests:",sig)
            for t in (1,2,3):enumerate7(exe,t)
