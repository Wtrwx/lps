"""Use rational enclosures and exact integer checks to audit the calculations.
Does not recompile Lean or by itself substitute for running the search programs.
"""
from fractions import Fraction as F
import csv
from math import gcd
from itertools import combinations_with_replacement
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
base=Path(__file__).resolve().parent/"results"


def log_interval(a):
    assert a>=1
    y=(F(a)-1)/(F(a)+1)
    t=80
    lo=2*sum(y**j/j for j in range(1,2*t,2))
    return lo,lo+2*y**(2*t+1)/((2*t+1)*(1-y*y))


def scores():
    q=F(13,4)
    r=F(226,1000)
    for d,u,v in [(F(5,6),635,269),(F(2,3),568,218)]:
        for L,w in [(F(4,3),u),(F(12),v)]:
            # exp(-sigma/2) = L^(-1/8). All quantities are positive.
            assert (q*d*(2-d))**4/L > (1+(q-1)*F(w,2000))**8
    assert F(635+269,4000)==r
    assert (635*5+269*3)<=4000
    for m in (1,2):
        assert r*m+(1-F(m,3))/2 <= F(3,4)
    for m in (3,4,5):
        assert (r-F(568+218,4000))*m <= F(3,4)
    lo=lambda x:log_interval(x)[0]
    hi=lambda x:log_interval(x)[1]
    B=2*hi(q)+2*(q/(q-1)*hi(q)-lo(q-1))-F('4.83')
    upper=(F(4,3)+r+1)*hi(2)+hi(3)+max(0,hi(12)+B)
    delta=r-F(1,6)
    assert upper<F('4.669')<F('4.688')<114*delta*lo(2)
    assert 13*delta>F(3,4) and 60<114*lo(2)
    assert 2**114*77**42<3**42*16**78 and 78**42<16*77**42
    assert 16**78>76*15**78 and 16*76>15*77
    assert 36**185>183*35**185 and 36*183>35*184
    # Additional cross-check of the smaller, exploratory constants.
    small=F('.368')+hi(3)/4-F('.31891')+F('.10729')*hi(2)+hi(2)/6+5*hi(3)/36
    assert small<F('.667')<41*lo(2)*(F('.10729')-F(1,12))
    assert F(3,8)<16*(F('.10729')-F(1,12))
    print("Score and log bounds passed.")


def data(name):
    with (base/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def coverage():
    for name in ["box36","verify_box36"]:
        rows=data(name)
        assert [int(t['k']) for t in rows]==list(range(4,186))
        assert all(int(t['height'])==36 and int(t['terms'])+1==int(t['k'])
                   and not int(t['hits']) for t in rows)
        print(name,sum(int(t['nodes']) for t in rows),"nodes")
    p=data("sieve")
    q=data("cross")
    assert len(p)==len(q)==72
    # Independent list of expected boxes via integer binary search, without GMP.
    primes=[i for i in range(2,78) if all(i%j for j in range(2,i))]
    for k,(row,rep) in enumerate(zip(p,q),6):
        cnt=mx=0
        for a,b,c in combinations_with_replacement(range(1,k),3):
            if a+b+c>=k or gcd(a,b,c)!=1:continue
            if k<=7 and (a,b,c) in [(1,1,1),(1,1,2)]:continue
            rad=1
            for prime in primes:
                if a*b*c%prime==0:rad*=prime
            limit=2**114*gcd(a,b)*gcd(b,c)*gcd(c,a)*rad**13
            left,right=1,2
            while right**k<limit:right*=2
            while left+1<right:
                m=(left+right)//2
                if m**k<limit:left=m
                else:right=m
            if left**k>(a+b+c-1)*(left-1)**k:continue
            cnt+=len({a,b,c})
            mx=max(mx,left)
        for v in row,rep:
            assert (k,cnt,mx,0)==tuple(int(v[j]) for j in ['k','sign_cases','max_base','solutions'])
    for rows in [p,q]:
        print("cases, lattices, tested pairs",*[sum(int(t[j]) for t in rows)
                                               for j in ['sign_cases','lattices','tested_pairs']])
    a,b=data("three"),data("independent")
    assert len(a)==len(b)==68
    for t,u in zip(a,b):
        assert all(t[j]==u[j] for j in t if j!="probes")
        assert int(t['solutions'])==0
    for v in a,b:
        assert sum(int(t['probes']) for t in v[:-1])==int(v[-1]['probes'])


def experiments():
    # Independent enumeration of vectors in the l1 ball for small test rows.
    def brute(i,budget,target):
        if i==1:return abs(target)<=budget and (target!=0 or budget<start)
        for c in range(-budget,budget+1):
            if brute(i-1,budget-abs(c),target-c*i**k):return True
        return False
    rows=data("shortest")
    assert len(rows)==90
    for row in rows:
        k,s,m=map(int,[row["k"],row["s"],row["min_length"]])
        v=list(map(int,row["coefficients"].split()))
        assert len(v)==s and sum(map(abs,v))==m
        assert sum(i**k*c for i,c in enumerate(v,1))==0
        if s==2:assert m==1+2**k
        if k<=7 and 3<=s<=7:
            start=m-1
            assert not brute(s,start,0)
    print("All 90 identities and small independent minimum checks passed.")


if __name__=="__main__":
    scores()
    coverage()
    experiments()
