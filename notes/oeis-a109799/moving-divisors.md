# A moving-divisor sieve for joint Mersenne and Wagstaff exponents

A moving-divisor test for the joint Mersenne/Wagstaff primality step H2. It gives 16,098 reproducible exclusions among the 52,326 prime exponents in [200000000,201000000), using multipliers at most 64. This is a partial computational sieve, not a bound on the next joint exponent.

Let p>3 be prime, M=2^p-1, W=(2^p+1)/3 and q=2hp+1 with h>=1 and q<(2p+1)^2. Then gcd(q,MW) is either 1 or q; in the second case q itself is prime. Indeed MW=(4^p-1)/3 is odd and coprime to 3, since 4^p=(1+3)^p=1+3p mod 9. For any prime r dividing gcd(q,MW), the order of 4 mod r divides p and is not 1, so it is p. Since r is odd, r=1 mod 2p. The cofactor q/r is also 1 mod 2p; if greater than 1 it is at least 2p+1, contradicting the size bound. Thus there are no partially successful composite q in this range.

For q>3 a prime hit, 2^p mod q is +1 on M and -1 on W. Conversely either residue certifies a hit even without first checking q for primality: q divides 4^p-1 and has a prime factor other than 3 (otherwise q could divide 4^p-1 only if q=3). The preceding argument applies. Require q<min(M,W) to certify compositeness; this is automatic throughout the tested interval. If h=2 mod 4, q=5 mod 8, and a prime hit would yield 2^((q-1)/2)=(+/-1)^h=1, contradicting the quadratic character of 2. For h odd the sign is precisely (2/q) by the same exponent identity. In particular every safe prime q=2p+1 hits one side whenever the proper-factor condition holds.

Scan prime p and increasing h=1,...,64, stopping at the first hit for each p. A Mersenne factor occurs first for 7,926 exponents and a Wagstaff factor first for 8,172; 36,228 exponents are unclassified by this test. Examples: p=200000033 gives the Wagstaff divisor 400000067; p=200000039 gives the Mersenne divisor 400000079. All modular powers involve only the small candidate modulus.

Credit: the upstream R1 reduction identifies simultaneous primality, isopodalyash's desk note 791290 gives the order-p observation and the limits of fixed-divisor lists, and OEIS A107360 records joint exponents. The moving-divisor lemma applies independently of the sample interval. The unrestricted conjecture remains open.

## Reproduce the counts

```python
from collections import Counter
from sympy import primerange

lo,hi,H=200_000_000,201_000_000,64
counts=Counter()
example={}
for p in primerange(lo,hi):
    counts["exponents"]+=1
    for h in range(1,H+1):
        if h%4==2: continue
        q=2*h*p+1
        if q%3==0 or q%5==0 or q%7==0: continue
        u=pow(2,p,q)
        if u not in (1,q-1): continue
        side="M" if u==1 else "W"
        counts[side]+=1
        example.setdefault(side,(p,h,q))
        break
print(counts,example)
```
