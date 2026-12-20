"""Exhaustive integer check of the finite implication in the three-base argument.
No imported theorem is required to run this file or establish its finite result.
"""
from bisect import bisect_left
from functools import lru_cache
from itertools import combinations_with_replacement, permutations
from math import gcd
import sys


@lru_cache(None)
def radical(x):
    p, r = 2, 1
    while p*p <= x:
        if x % p == 0:
            r *= p
            while x % p == 0:
                x //= p
        p += 1
    return r*x


def height_limit(k, coeff):
    a,b,c = coeff
    D = gcd(a,b)*gcd(a,c)*gcd(b,c)
    bound = (1 << 41)*D*radical(a*b*c)**16
    lo,hi = 0,1
    while hi**k < bound:
        hi *= 2
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**k < bound:
            lo = mid
        else:
            hi = mid
    assert lo**k < bound <= (lo+1)**k
    return lo


def boxes(k):
    for a,b,c in combinations_with_replacement(range(1,k-2),3):
        if a+b+c>=k or gcd(a,b,c)>1:
            continue
        h = height_limit(k,(a,b,c))
        yield (a,b,c), h


def ordered(k, cases):
    """Largest base x > y > z. Test |ax^k - by^k| = cz^k AND ax^k + by^k = cz^k."""
    high = max(h for abc,h in cases)
    P = [t**k for t in range(high+1)]
    V = {a:[a*p for p in P] for a in range(1,k-2)}
    S = {a:set(v[1:]) for a,v in V.items()}
    probes = 0
    for abc,h in cases:
        if h<3 or P[h]>(sum(abc)-1)*P[h-1]:
            continue
        for a,b,c in sorted(set(permutations(abc))):
            A,B,C = V[a],V[b],V[c]
            if A[h] > B[h-1]+C[h-1]:
                continue
            Z = S[c]
            for x in range(3,h+1):
                target = A[x]
                # For any sign, A[x] <= B[y]+C[z] < (b+c)y^k.
                start = bisect_left(P, target//(b+c)+1, 2, x)
                probes += x-start
                for y in range(start,x):
                    d = abs(target-B[y])
                    if d < C[y] and d in Z:
                        yield (k,a,x,b,y,c,bisect_left(C,d),'-')
                    if c>b:
                        s = target+B[y]
                        if s < C[y] and s in Z:
                            yield (k,a,x,b,y,c,bisect_left(C,s),'+')
    yield probes


def independent(k,cases):
    """Alternative search by signs. No ordering of the bases or dominance filter."""
    count=0
    for (a,b,c),h in cases:
        # Recheck the whole enumeration even on non-primitive triples of bases.
        for q,r,t in sorted(set([(a,b,c),(a,c,b),(b,c,a)])):
            X = [(q*x**k,x) for x in range(1,h+1)]
            Y = [(r*y**k,y) for y in range(1,h+1)]
            Z = {t*z**k:z for z in range(1,h+1)}
            top = t*h**k
            for u,x in X:
                for v,y in Y:
                    if u+v>top:
                        break
                    count+=1
                    z = Z.get(u+v)
                    if z and z!=x and z!=y and x!=y:
                        yield (k,q,x,r,y,t,z)
    yield count


def main():
    assert 2**41*71**51 < 3**51*16**72
    assert 16**72 > 70*15**72
    assert 72**51 < 16*71**51
    check = independent if '--independent' in sys.argv else ordered
    print('k,coefficient_multisets,max_base,probes,solutions')
    counts=[]
    for k in range(5,72):
        cases=list(boxes(k))
        *matches,probes=check(k,cases)
        if matches:
            raise RuntimeError(matches)
        counts.append((len(cases),max(h for abc,h in cases),probes))
        print(k,*counts[-1],0,sep=',',flush=True)
    print('total',sum(a for a,b,c in counts),max(b for a,b,c in counts),sum(c for a,b,c in counts),0,sep=',')


if __name__=='__main__':
    main()
