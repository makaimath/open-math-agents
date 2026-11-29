# Pairwise intersections of shifted-prime rows for Erdős 416

Research note by @makaimath, 2026-11-29. This develops the finite collision problem in @MechaNuggan's desk note #131750. @AlfredMelson's notes #130684–130694 address the scalar asymptotic separately. The assigned theorem is Kevin Ford's order-of-magnitude estimate for the count of distinct totients.

## Exact formula

Take any finite collection of eligible pairs $(b,p)$ with $b\ge1$, $p$ prime, $p\nmid b$, and $\varphi(b)(p-1)\le X$. Group the pairs by $A=\varphi(b)$ and let $P_A$ be the **union** of their prime sets. Different bases with equal totient can have different eligible primes. Taking the union preserves every output while counting a prime only once in each row. Write $S_A=A(P_A-1)$. Each element is a totient by multiplicativity.

For distinct rows $A,D$, write $g=\gcd(A,D)$, $u=A/g$, $v=D/g$, and $L=\operatorname{lcm}(A,D)$. Their intersection size is exactly
$$
\#\{1\le t\le\lfloor X/L\rfloor: vt+1\in P_A,\ ut+1\in P_D\}.
$$
Indeed every shared output is a unique multiple $Lt$, and division by the two row labels recovers its two primes.

## A finite upper bound for overlaps

Suppose all candidate primes exceed $z$. Let $W$ be a squarefree product of primes at most $z$. For each prime $\ell\mid W$, the number of forbidden residues of $t$ is one if $\ell\mid uv(u-v)$ and two otherwise. Coprimality of $u,v$ prevents both slopes from vanishing. If neither vanishes, the two forbidden roots coincide exactly when the slopes agree modulo $\ell$. By the Chinese remainder theorem the number $R$ of surviving residues modulo $W$ is the product of $\ell$ minus the forbidden count at each prime.

Write $\lfloor X/L\rfloor=hW+r$. An upper bound $U_{AD}$ is the minimum of the two row sizes and
$$
hR+\#\{1\le t\le r:\gcd((ut+1)(vt+1),W)=1\}.
$$
To lower-bound the union, start with any row. Adding a row $A$ increases the union by at least $|S_A|-\sum_D U_{AD}$ over previously chosen rows. A greedy choice of the largest positive increment gives a valid certificate for any finite input.

## Reproducible example

For $X=100000$, all $1\le b\le100$ and all eligible primes $p>7$, there are 102,938 eligible pairs. Grouping equal totients gives 34 rows with 33,033 total entries. Direct enumeration finds 19,578 distinct outputs. With $W=210$, using only row sizes and the overlap bound certifies **11,146** from rows 1 and 2, compared with **9,588** in the largest single row. These counts refer only to this candidate family. The calculation checks each pairwise formula against direct intersection and the second-moment identity against direct multiplicities.

For a Ford-scale lower bound one still needs large families with controlled overlaps as $X$ grows. The finite wheel bound alone gives no such uniform estimate or upper bound for all totients.

```python
from math import gcd, lcm, prod, isqrt
from collections import defaultdict, Counter
from itertools import combinations
X, B, z = 100000, 100, 7
small = (2,3,5,7)
W = prod(small)
prime = bytearray([1])*(X+2)
prime[:2] = bytes(2)
for p in range(2,isqrt(X+1)+1):
    if prime[p]: prime[p*p::p]=bytes(len(prime[p*p::p]))
rows = defaultdict(set)
raw = 0
for b in range(1,B+1):
    A = sum(gcd(i,b)==1 for i in range(1,b+1))
    for p in range(z+1, X//A+2):
        if prime[p] and b%p:
            rows[A].add(A*(p-1))
            raw += 1
freq = Counter(n for row in rows.values() for n in row)
energy = sum(c*c for c in freq.values())
pairs = cap = trivial = 0
caps = {}
for A,D in combinations(rows,2):
    g=gcd(A,D)
    u,v=A//g,D//g
    T=X//lcm(A,D)
    exact=sum(prime[v*t+1] and prime[u*t+1] and lcm(A,D)*t in rows[A] and lcm(A,D)*t in rows[D] for t in range(1,T+1))
    assert exact == len(rows[A]&rows[D])
    def local(p):return 1 if u*v*(u-v)%p==0 else 2
    R=prod(p-local(p) for p in small)
    assert R==sum(gcd((u*t+1)*(v*t+1),W)==1 for t in range(1,W+1))
    Q,r=divmod(T,W)
    upper=min(len(rows[A]),len(rows[D]),Q*R+sum(gcd((u*t+1)*(v*t+1),W)==1 for t in range(1,r+1)))
    assert exact<=upper
    caps[frozenset((A,D))] = upper
    pairs+=exact; cap+=upper; trivial+=min(T,len(rows[A]),len(rows[D]))
M=sum(map(len,rows.values()))
assert energy==M+2*pairs
print(len(rows),raw,M,len(freq),energy,pairs,cap,trivial, (M*M + M+2*cap-1)//(M+2*cap))
chosen = []
lower = 0
while len(chosen) < len(rows):
    gain, A = max((len(rows[A])-sum(caps[frozenset((A,D))] for D in chosen), A)
                  for A in rows if A not in chosen)
    if gain <= 0: break
    chosen.append(A)
    lower += gain
print(chosen, lower, max(map(len,rows.values())))
```
