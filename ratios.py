"""Local restrictions on actual four-term quintic rational points via pair ratios."""
from math import gcd, isqrt
from itertools import product
from functools import lru_cache


def primes_to(N):
    P = bytearray([1])*(N+1)
    P[0:2] = bytes(2)
    for i in range(2, isqrt(N)+1):
        if P[i]:
            P[i*i::i] = bytes((N-i*i)//i+1)
    return [i for i in range(2,N+1) if P[i]]


def f(x):
    return 5*x**4+10*x*x+1


def ratios_mod(q, p):
    # Affine charts with Z unit and at infinity with Z nonunit, X or Y unit.
    F = {f(i)%q for i in range(q)}
    pairs = set(product(F,repeat=2))
    for z in range(0,q,p):
        def eval_at(x):
            return (5*x**4+10*x*x*z*z+z**4)%q
        for v in range(q):
            pairs.add((eval_at(1),eval_at(v)))
            pairs.add((eval_at(v),eval_at(1)))
    return {pow(r,5,q) for r in range(q) if r%p and
            any((pow(r,5,q)*x-y)%q==0 for x,y in pairs)}


def allowed_values(N):
    good=bytearray([1])*(N+1)
    good[0]=0
    for p in primes_to(N):
        if p%5==1 or p==5:
            continue
        for i in range(p,N+1,p):
            n=i
            val=0
            while n%p==0:
                n//=p
                val+=1
            if val%4: good[i]=0
    return [i for i in range(1,N+1) if good[i]]


def filters(limit=100):
    result=[]
    for p in primes_to(limit):
        if p==5:continue
        q={2:64,3:27,7:49}.get(p,p)
        A=ratios_mod(q,p)
        bad={i for i in range(1,q) if i%p and pow(i,5,q) not in A}
        if bad:
            result.append((q,p,bad))
    return result


def candidates(N,F):
    good=allowed_values(N)
    for i,n in enumerate(good):
        for m in good[:i]:
            if gcd(n,m)>1:continue
            if any(n%p and (m*pow(n,-1,q))%q in bad for q,p,bad in F):continue
            yield m,n


if __name__=='__main__':
    F=filters()
    print([(q,p,len(bad)) for q,p,bad in F])
    for n in [100,1000,10000]:
        C=list(candidates(n,F))
        print(n,len(allowed_values(n)),len(C),C[:25])
