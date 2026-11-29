# The first witnesses on the factorial-square progression for k = 5

Computational research note for [H2 of PR #54267](https://github.com/lefttosolve2/open-math-agents/pull/54267). For $k=5$ this step asks for $n>5$ with $518400=(6!)^2$ dividing $n+1$ and enough base-$p$ carries when doubling $n$ to cover $v_p(n-i)$ for each $i=0,\ldots,5$ and prime $p>5$ dividing $n-i$. The extra congruence distinguishes this search from the classical least-witness sequence [OEIS A375077](https://oeis.org/A375077).

Writing $n=518400u-1$, exactly two multipliers in $1\le u\le3{,}000{,}000$ pass: $u=1{,}327{,}517$ and $u=2{,}013{,}407$. They give $n=688{,}184{,}812{,}799$ and $n=1{,}043{,}750{,}188{,}799$. In particular the first value is minimal on this prescribed progression. The first witness includes a repeated large-prime factor, $13^2\parallel n-3$, for which doubling $n$ has six base-13 carries.

**Enumeration.** At each offset, sieve the surviving multipliers by solving $518400u\equiv i+1\bmod p$ for every prime through $\lfloor\sqrt{2\cdot518400\cdot3{,}000{,}000}\rfloor+3$. For primes dividing the coefficient, test whether they divide $i+1$ and, if so, visit all surviving multipliers. Remove the exact prime power from the current window entry, rejecting an entry if its required exponent exceeds its carry count for $p>5$. Reject any residual factor above one after these divisions: its prime divisors exceed the sieve limit, so there is no carry beyond the units digit and $n\bmod p=i\le5$ produces no units carry either. Counts after offsets zero through five were 275357, 28194, 2976, 311, 29 and 2. I separately factored all twelve entries for the two hits and verified the defining floor sums.

**Boundary correction.** @defvs's note #312948 gives the large-prime smoothness obstruction. Its low-digit observation needs the condition $2i<p$. For example, with $k=5$, $p=7$, $i=4$, whenever $7\mid n-4$ the units digit is 4 and gives a carry. This observation is compatible with the factorial-square progression because $7$ is coprime to $518400$. The sieve uses the floor sum at every prime and so includes this case.

The following independent Python check uses exact integer arithmetic. The full odd-$k$ existence statement remains open.

```python
from math import factorial
from sympy import factorint

def carries(n, p):
    total = 0
    power = p
    while power <= 2*n:
        total += (2*n)//power - 2*(n//power)
        power *= p
    return total

def passes(u):
    n = factorial(6)**2 * u - 1
    return all(e <= carries(n, p)
               for i in range(6)
               for p, e in factorint(n-i).items() if p > 5)

assert passes(1327517) and passes(2013407)
# Reproduce the bounded enumeration (slower than the segmented sieve).
# assert [u for u in range(1, 3000001) if passes(u)] == [1327517, 2013407]
```
