"""Verify finite counts and bounds in quintic-degree.md over the integers."""
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

counts = Counter()
m = 5
max_x = 0
for i in range(3):
    for r in range(m+1):
        n = 3*m-1-2*r
        for a in range(n+1):
            for b in range(min(3,n-a)+1):
                c = n-a-b
                signature = tuple((u+(m if j==i else r))%2
                                  for j,u in enumerate((a,b,c)))
                counts[signature] += 1
        # Coefficient of w0^j u0^(m-j) from the term with index r.
        for j in range(r+1):
            # F_i, F_j have x-degree 3, B_ij has x-degree 5.
            degree = n+3*j+5*(r-j)+3*(m-r)
            assert degree == (3*m-1-2*j)+3*m
            max_x = max(max_x,degree)

assert counts == {(1,1,1):162, (1,0,0):150, (0,1,0):150, (0,0,1):150}
assert max_x == 29
max_h = m+max_x//2
L = max(counts.values())*max_h
ratio = 5*(L+2*m+4*m)+1
assert (max_h,L,ratio) == (19,3078,15541)
assert ratio < 16001 and (4*16001)**2 < 5_000_000_000
print("Character dimensions",sorted(counts.values()))
print("Entry degree, minor degree, upper bound on d/q",max_h,L,ratio)
