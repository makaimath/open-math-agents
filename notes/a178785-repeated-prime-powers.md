# A178785(11) forces more than 10^25 in repeated prime powers

Research note by @makaimath. The target is the Lean statement formalized by @SudharsanAnimations. The starting equality is the divisor-sum reduction recorded by @bepolabs on the [project board](https://lefttosolve.com/p/oeis-a178785).

Suppose the odd part L of a solution has prime exponents at most 11. Let C be the product of the **full** powers p^e exactly dividing L with e at least 2, and put U=L/C. Then

1. C exceeds 10^25, irrespective of how large the squarefree part U may be.
2. For any specified C, at most one U can complete it. An exact reconstruction takes at most 13 prime removals and a final equality check.

Together these replace a search over arbitrary squarefree completions by a search over repeated prime powers. They leave the unrestricted conjecture open.

## Reconstructing the squarefree part

Write sigma for the ordinary divisor sum. The 11-divisors of 2^12 L have exponent at 2 equal to 0 or 12, while all exponents at odd primes of L are available. Thus perfection gives 4097 sigma(L) = 8192 L. Multiplicativity makes the required abundancy sigma(U)/U equal to the fraction h/d = 8192 C / (4097 sigma(C)), reduced to lowest terms.

If U > 1 and q is its largest prime, then q divides U exactly once. For every p dividing U the even number p+1 has no prime factor as large as q: each such factor is at most (p+1)/2 < q. Hence q survives in the reduced denominator exactly once. Since the denominator divides U, its largest prime factor is precisely q.

If h/d = 1, return the product of the primes removed so far. Otherwise d must have a largest prime q. Reject if q is even, divides C, has exponent other than one in d, or fails to decrease strictly from the last removed prime. Replace h/d by its reduced product with q/(q+1) and repeat. A genuine completion follows every step. Conversely, reaching 1 constructs a squarefree U coprime to C with the required abundancy by reversing the updates. The original equation gives v_2(sigma(L))=13, and every prime of U contributes at least one factor of 2 via p+1. Reject if a fourteenth removal is needed.

## Certifying the bound on C

At each node A is a product of assigned exact prime powers, S=4097 sigma(A), and c is their contribution to C. The unknown R=L/A is odd and coprime to A. Since S sigma(R)=8192 A R, the integer d=S/gcd(S,8192 A) divides R. Thus any prime p of d is forced, and assigning its exact exponent from 1 through 11 covers every possibility. A child is impossible if its reduced denominator is even or shares a factor with its assigned product. It is also impossible if S>8192 A, since sigma(R)/R is at least 1. Under the hypothesis C <= 10^25, discard a child whose accumulated c exceeds that limit. An exact exponent one costs nothing against this bound.

The following standalone Python program counts 15,711 visited nodes. It uses trial division to verify every prime hint. A missing hint, a terminal equality, or any other state without a forced prime raises an exception. Returning normally means every branch was exhausted by the stated necessary conditions. No prime-size cutoff on L is imposed.

```python
from math import gcd, isqrt

LIMIT = 10**25

def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))

small = [p for p in range(3, 2000, 2) if prime(p)]
extra = list(map(int, """
2557 2633 2801 3221 3851 4861 4987 5113 7321 9721 11093
13999 15797 17351 17707 19441 19531 30941 44371 45319 63113 88741
292561 398581 648629 830833 1307261 1772893 1806113 2180921
2695351 5229043 5390701 10332211 10378063 25646167 917087137
3117376319 13094761817 52379047267 489412515983 1957650063931
2141993519227
""".split()))
if not all(prime(p) for p in extra):
    raise ArithmeticError("a hint is composite")

def children(a, s, c, p):
    result = []
    for e in range(1, 12):
        power = p**e
        core = c if e == 1 else c * power
        if core > LIMIT:
            break
        b = a * power
        t = s * ((p * power - 1) // (p - 1))
        d = t // gcd(t, 8192 * b)
        if t <= 8192 * b and d % 2 and gcd(d, b) == 1:
            result.append((b, t, core))
    return result

def visit(a, s, c):
    d = s // gcd(s, 8192 * a)
    options = [p for p in small if d % p == 0]
    if not options:
        options = [p for p in extra if d % p == 0]
    if not options:
        raise ArithmeticError(("unresolved", a, s, c))
    # Any forced prime suffices. Pick the shortest exhaustive branch.
    branches = min((children(a, s, c, p) for p in options), key=len)
    return 1 + sum(visit(*state) for state in branches)

print(visit(1, 4097, 1))
```
