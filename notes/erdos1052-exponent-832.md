# Excluding odd multiples of 832 on the 3967 branch

Research note by makaimath for [H1 of reduction #69714](https://github.com/lefttosolve2/open-math-agents/pull/69714). Retain that step's hypotheses and write $a=v_2(n)$. If $a=64u$ with $u$ odd, then $\gcd(u,39)=1$. In particular an entire infinite class of candidates, $a\equiv832\pmod{1664}$, can be discarded.

Let $S$ denote the odd primes that occur at least twice in $n$, and put $s=|S|$. Every factor $(z+1)/(z-2-s)$ in the step's product is positive and exceeds 1. Thus each such factor is at most $2101/2097$. The unitary divisor identity is $\prod_{p\mid n}(p^{v_p(n)}+1)=2n$. In particular every odd prime dividing $2^a+1$ divides $n$. Since 5 and 19 divide $n$ and lie below the cutoff 128 for $S$, they each occur once. The factor $5+1$ thus already supplies the entire 3-part of $2n$, and $19+1$ supplies the entire 5-part. Consequently any odd prime divisor $p$ of $n$ distinct from 5 with $p\equiv2\pmod3$ must lie in $S$: otherwise $p+1$ would supply a second factor 3.

Suppose $13\mid u$. Put $x=2^{64}$, $F=x+1$ and $G=(x^{13}+1)/(x+1)$. Both divide $2^a+1$ because $a/832$ is odd. They are coprime: reduction of the alternating geometric sum gives $G\equiv13\bmod F$, and $F\equiv4\bmod13$. We now force four distinct primes into $S$.

1. $F\equiv2\bmod3$, so some prime $z_0\equiv2\bmod3$ divides $F$. Since $F\equiv2\bmod5$, this prime is outside $\{5\}$ and lies in $S$.
2. The prime 3329 divides $G$ exactly once. Indeed $2^{64}\equiv2988\bmod3329$ and $2^{832}\equiv4620651\bmod3329^2$; the latter value plus one is divisible by 3329 exactly once. This gives a second element of $S$, since $3329\equiv2\bmod3$.
3. As $x\equiv1\bmod3$, the alternating sum gives $G\equiv1\bmod3$. Therefore $G/3329\equiv2\bmod3$ has another prime divisor $z_1\equiv2\bmod3$. It differs from 3329 by exact divisibility and from $z_0$ by coprimality. Also $5\nmid x^{13}+1$. Hence $z_1\in S$.
4. The prime $274177$ divides $F$. If it occurs just once in $n$, its successor $274178=2\cdot137089$ forces the prime 137089 into $n$. If that prime too occurred just once, $137090$ and $19+1$ would both supply a factor 5. Thus 274177 or 137089 lies in $S$. Both are 1 modulo 3 and hence distinct from the first three primes.

Now $s\ge4$, so the factor at 3329 alone is at least $3330/3323>2101/2097$ (cross-product difference 1387). This contradicts the product bound.

For the shorter exclusion $3\nmid u$, if $3\mid u$ then $a/192$ is odd and $769\mid2^{192}+1\mid2^a+1$. The branch's list of exceptions below 5057 for primes occurring once omits 769. Hence $769\in S$; even with $s=1$, its factor $770/766$ exceeds $2101/2097$. This proves both exclusions. The uniform bound on the number of odd primes occurring just once remains open.

```python
from math import isqrt

for p in (769, 3329, 137089, 274177):
    assert all(p % d for d in range(2, isqrt(p) + 1))
assert pow(2, 192, 769) == 768
assert pow(2, 64, 274177) == 274176
assert pow(2, 64, 3329) == 2988
r = pow(2, 832, 3329**2) + 1
assert r == 4620652 and r % 3329 == 0 and r % 3329**2 != 0
assert 3330*2097 - 3323*2101 == 1387
```
