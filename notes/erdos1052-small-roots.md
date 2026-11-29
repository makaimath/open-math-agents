# A small root in the squarefree prime-divisor chains

Under the hypotheses of [step H2](https://lefttosolve.com/p/Erdos1052.erdos_1052.R1.H2.R1.H1.R1.H1.R1.H3.R1.H1.R1.H1.R1.H1.R2.H2), at least one of 7, 11, 17, 23 must be a root, in addition to the isolated root 5. This gives four explicit branches for a chain search. Building on @keithtyser's unique-successor observation and smooth-root description, write a=v2(n), e=v3(n). Since e=2 mod 4, 5 divides 3^e+1. It occurs just once in 2n, hence in no p+1, and 5+1=6 has no S divisor. If a<=1 then the v2 ledger a=sum v2(p+1) forces S={5}, a=1, and the v3 ledger gives e=2, impossible.

For each other root r, its unique forward path p_0=r,p_1,... satisfies p_(k+1)+1 >= 2*p_k (odd primes), hence p_k >= 1+2^k*(r-1). Every vertex is reached from some root by finite descent; overlaps only overcount. Thus the sum of 1/p over S except 5 is bounded by the sum of 2/(r-1) over the other roots. If none is <=23, all candidates are primes r=2^i*3^j-1>23, i>=1,j>=0. Exact finite arithmetic gives sum < 0.24413 for 1<=i<=12, 0<=j<=8: sum Fraction(2,r-1) over those index pairs with r>23 and r prime (trial division through isqrt(r) suffices). The remaining terms sum to at most 3*((3/2)*2^(-12)+(3/2)*3^(-9)) < 0.00133, by 2/(x-2)<=3/x for x>=6. Total < 0.246. Expanding the product and bounding each elementary symmetric sum by the corresponding power of the reciprocal sum gives product_{p in S}(1+1/p) < (6/5)/(1-0.246) < 1.592. But unitary perfection gives exactly 2/((1+2^(-a))*(1+3^(-e))) >= 2/((5/4)*(1+3^(-6))) > 1.597. Contradiction. Enumerating smooth-shift roots between 5 and 23 gives 7,11,17,23. This necessary condition does not establish a uniform bound on path length.

The finite bound can be checked with standard Python.

```python
from fractions import Fraction
from math import isqrt

finite = Fraction(0)
for i in range(1, 13):
    for j in range(9):
        r = 2**i * 3**j - 1
        if r > 23 and all(r % d for d in range(2, isqrt(r) + 1)):
            finite += Fraction(2, r - 1)
tail = 3 * Fraction(3, 2) * (Fraction(1, 2**12) + Fraction(1, 3**9))
assert finite + tail < Fraction(246, 1000)
```
