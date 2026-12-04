"""Integer-only block certificates for the A249669 floor inequality."""
from math import isqrt
import numpy as np

LIMIT = 100_000_000
# Include enough extra primes to cover the gap after the last prime below LIMIT.
sieve = np.ones(LIMIT+1001, dtype=bool)
sieve[:2] = False
for d in range(2, isqrt(len(sieve)-1)+1):
    if sieve[d]:
        sieve[d*d::d] = False
primes = np.flatnonzero(sieve)
count = int(np.searchsorted(primes, LIMIT, side="right"))
assert count < len(primes)
gaps = np.diff(primes[:count+1])

def passes(first, last):
    # Array indices start at zero; the last prime index in the theorem is last+1.
    p = int(primes[first])
    g = int(gaps[first:last+1].max())
    h = p.bit_length()-1
    t = 1 << h
    return 3*(last+1)*g*(p+t) <= 2*p*(h*(p+t)+3*(p-t))

first = 0
blocks = []
fallback = []
while first < count:
    if not passes(first,first):
        n = first+1
        p,q = map(int,primes[first:first+2])
        assert pow(q,n) < pow(p,n+1)
        fallback.append((n,p,q))
        first += 1
        continue
    # Locate the maximal right endpoint by exponential search, then bisection.
    step = 1
    while first+step < count and passes(first, first+step):
        step *= 2
    lo,hi = first,min(count,first+step+1)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if passes(first,mid):
            lo = mid
        else:
            hi = mid
    blocks.append((first+1,lo+1,int(gaps[first:lo+1].max())))
    first = lo+1
print("prime indices:",count,"last pair:",list(map(int,primes[count-1:count+1])))
print("blocks:",blocks)
print("exact fallback:",fallback)
