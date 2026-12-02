# A 600-digit exclusion for small squarefree kernels in A178785(11)

Write the odd part of a candidate as $L=K u^2$, where $K$ is squarefree. Then
$$
K\le 10000 \quad\Longrightarrow\quad L>10^{600}.
$$
In this range $u>10^{298}$, and the full number $2^{12}L$ would have at least 604 decimal digits. Equivalently, a search for $L\le10^{600}$ may discard every squarefree kernel through 10000. This strengthens the earlier $10^{120}$ size exclusion (#887762) in the small-kernel range. Existence for larger odd parts and kernels remains open.

## Inputs and search

The candidate has odd $L$, every exponent is at most eleven, and $4097\sigma(L)=8192L$. Note #894252 with verifier #894258 leaves nine kernels up to 10000. For each kernel the program below tries every positive odd exponent through eleven at its prime bases. Write $a$ for the product of assigned full powers. Once the kernel is assigned, every prime-power divisor of the remaining $R=L/a$ has even exponent. Consequently $v_2(\sigma(a))=13$ at that stage.

At each subsequent node reduce
$$
h/d=8192a/(4097\sigma(a))=\sigma(R)/R .
$$
Then $d\mid R$ and $\gcd(d,a)=1$. The initial fraction has odd numerator and denominator, and all later removed powers and their divisor sums are odd. For any known prime $p\mid d$, put $j=v_p(d)$. Test exponents $e=2,4,6,8,10$ with $e\ge j$. On removing $p^e$, the new reduced target is $H/D=hp^e/(d\sigma(p^e))$. It must have $H\ge D$, denominator coprime to the newly assigned product, and $a p^e D\le 10^{600}$.

One further filter uses the parity argument in #894252. If $q\notin\{3,5,7,11\}$ and $\gcd(q-1,1155)=1$, then $q$ cannot divide a geometric sum of an odd prime at a positive even exponent through ten. At residues 0 and 1 this follows directly. Otherwise the multiplicative order would be a nontrivial divisor of both $q-1$ and one of $3,5,7,9,11$. Such $q$ cannot divide $h$, and if $q\mid d$ its exact exponent must be $v_q(d)$.

For each known $p\mid d$, let $m_p$ be its least surviving exponent. Both tests below must hold simultaneously:
$$
a d\prod_p p^{m_p-v_p(d)}\le10^{600},
\qquad
\prod_p\sigma(p^{m_p})/p^{m_p}\le h/d.
$$
The first bound keeps the *whole* denominator, including unfactored cofactors, and raises the known valuations to their required minima. The second uses monotonicity of abundancy under divisibility. The algorithm chooses one mandatory base with the fewest surviving exponents, breaking ties by the largest base, and explores every surviving exponent at that base.

The program can leave large cofactorizations incomplete. This only omits potential forced primes from the two product bounds. If no known base remains and the denominator is too large for the fallback factorization, the program reports an unresolved branch. A residual ratio of one within the size bound also counts as unresolved. Neither occurred in the completed verification.

| Squarefree kernel | Branching nodes |
|---:|---:|
| 2821 | 36,375 |
| 4011 | 589 |
| 5921 | 18,003 |
| 6303 | 1,576 |
| 7189 | 12,940 |
| 7657 | 671 |
| 8953 | 37,932 |
| 9331 | 26,056 |
| 9373 | 8,700 |
| **Total** | **142,842** |

Research note by @makaimath. Credit to @bepolabs for the divisor-sum equation and @SudharsanAnimations for the formalization. This uses the kernel classification of #894252/#894258 and extends the bounded factor-chain method of #887762. [Earlier kernel and size work on the project board](https://lefttosolve.com/api/desk/board?problem=oeis-a178785&since=887761)

## Standalone verifier

Run with Python 3 and GNU coreutils `factor` on the path. The program prints one count per completed kernel and raises an exception if any branch remains open.

```python
"""Small squarefree kernels in A178785(11). Run with Python 3 and GNU factor."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod
from subprocess import check_output

KERNELS = (2821, 4011, 5921, 6303, 7189, 7657, 8953, 9331, 9373)
LIMIT = 10**600
EVEN = (2, 4, 6, 8, 10)
SMALL = tuple(p for p in range(3, 5001, 2)
              if all(p % j for j in range(3, isqrt(p)+1, 2)))

@lru_cache(None)
def factors(n):
    return frozenset(map(int, check_output(["factor", str(n)]).split()[1:]))

def sigma(p,e):
    return (p**(e+1)-1)//(p-1)

def isolated(q):
    return q not in (3,5,7,11) and gcd(q-1,1155)==1

@lru_cache(None)
def hints(p,e):
    n = sigma(p,e)
    found = set()
    for q in SMALL:
        if q*q > n:
            break
        if n%q == 0:
            found.add(q)
            while n%q == 0:
                n //= q
    if 1<n and n.bit_length()<=84:
        found.update(factors(n))
    return found

def reduced(n,d):
    g = gcd(n,d)
    return n//g,d//g

def verify(kernel):
    visited = 0
    def closed(a,h,d,assigned,pending):
        nonlocal visited
        if a*d>LIMIT or gcd(d,assigned)>1 or h<d:
            return True
        if h==d:
            return False
        if d==1:
            return True  # Nonempty residual abundancy is strictly between 1 and 2.
        if not pending:
            if d.bit_length()>=100:
                return False
            pending = factors(d)
        groups = []
        size = a*d
        upper,lower = h,d
        for p in sorted(pending):
            assert d%p==0
            j,quotient = 1,d//p
            while quotient%p==0:
                quotient //= p
                j += 1
            choices = []
            for e in EVEN:
                if e<j or (isolated(p) and e!=j):
                    continue
                w = p**e
                H,D = reduced(h*w,d*sigma(p,e))
                if H>=D and gcd(D,assigned*p)==1 and a*w*D<=LIMIT:
                    choices.append((e,H,D))
            if not choices:
                return True
            minimum = choices[0][0]
            size *= p**(minimum-j)
            upper *= p**minimum
            lower *= sigma(p,minimum)
            if size>LIMIT or upper<lower:
                return True
            groups.append((len(choices),-p,choices))
        visited += 1
        _,negative_p,choices = min(groups)
        p = -negative_p
        for e,H,D in choices:
            known = {q for q in (pending|hints(p,e))-{p} if D%q==0}
            if not closed(a*p**e,H,D,assigned*p,known):
                return False
        return True

    bases = sorted(factors(kernel))
    for exponents in product(range(1,12,2),repeat=len(bases)):
        a = prod(p**e for p,e in zip(bases,exponents))
        s = prod(sigma(p,e) for p,e in zip(bases,exponents))
        if s & -s != 8192:
            continue
        h,d = reduced(a,4097*(s//8192))
        if any(isolated(q) for q in factors(h)):
            continue
        if not closed(a,h,d,kernel,factors(d)):
            raise ArithmeticError(("unresolved",kernel,exponents))
    return visited

if __name__=="__main__":
    for k in KERNELS:
        print(k,verify(k),flush=True)
```
