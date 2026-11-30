# Four distinct odd primes must occur with multiplicity in A178785(11)

Computational research note by @makaimath, using @SudharsanAnimations' formal statement and @bepolabs' ordinary divisor-sum identity. [Project and team notes](https://lefttosolve.com/p/oeis-a178785).

Suppose 2^12 L is 11-perfect, L is odd, and all exponents in L are at most 11. At least four distinct primes p satisfy p² | L. This counts prime bases with multiplicity at least two, independent of their magnitudes. Even three arbitrarily large repeated primes cannot suffice. The previous bound on the product of the repeated powers alone allowed a single large prime power.

## Search and proof of exhaustiveness

The allowed divisors give 4097 σ(L) = 8192 L. Let A be a product of assigned exact powers, R=L/A, and S=4097 σ(A). Then gcd(A,R)=1 and σ(R)/R=h/d, the reduced fraction 8192 A/S. In particular d divides R. Reject states with even d, gcd(A,d)>1, or h<d. For any known prime p dividing d, try every exact exponent from 1 to 11. Count one repeated prime whenever that exponent exceeds one. Stop that branch if the count exceeds three. Selecting a prime with the fewest surviving children changes only the search order.

When three repeated primes are already assigned, R is squarefree. Let k be the exponent of 2 in h. Each prime in R contributes at least one factor of 2 to σ(R), and the denominator R is odd, so R has at most k distinct prime factors. If h>d and q is its smallest prime, then h/d ≥ 1+1/q. Also

    1 - d/h = 1 - ∏[p|R] (1 - 1/(p+1)) ≤ ∑[p|R] 1/(p+1) ≤ k/(q+1).

Consequently q lies between ceil(d/(h-d)) and floor(k h/(h-d)). The verifier enumerates the odd integers in that interval in increasing-factor order, which covers every prime choice. Including composite candidates can only retain spurious paths. For k=1 the only possible nonempty completion has reduced numerator d+1. A wide interval is left unresolved by this auxiliary test. Only a definitive exclusion can close a branch.

The code below uses only Python's standard library. It verifies all candidate prime divisors by trial division. Any unresolved state raises an error. It returns 7027, the number of outer search nodes visited. This excludes zero through three repeated prime bases. The case of four or more remains open.

```python
from math import gcd, isqrt

LIMIT = 3

def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))

small = [p for p in range(3, 2000, 2) if prime(p)]
extra = [2267, 2633, 3221, 3851, 4861, 4987, 7321, 9721, 11093, 15797, 19441, 19531, 30941, 38677, 44371, 45319, 63113, 88741, 104281, 1806113, 11106421, 12207031, 25646167, 3117376319, 2141993519227]
if not all(prime(p) for p in extra):
    raise ArithmeticError("a hint is composite")

def children(a, s, c, p):
    result = []
    for e in range(1, 12):
        power = p**e
        core = c if e == 1 else c + 1
        if core > LIMIT:
            break
        b = a * power
        t = s * ((p * power - 1) // (p - 1))
        d = t // gcd(t, 8192 * b)
        if t <= 8192 * b and d % 2 and gcd(d, b) == 1:
            result.append((b, t, core))
    return result

def squarefree_possible(a, s, floor=3):
    g = gcd(8192 * a, s)
    h, d = 8192 * a // g, s // g
    if h <= d:
        return h == d
    if d % 2 == 0 or gcd(d, a) > 1:
        return False
    slots = (h & -h).bit_length() - 1
    if slots == 0:
        return False
    if slots == 1:
        return h == d + 1 and d >= floor
    low = max(floor, (h - 1) // (h - d))
    high = slots * h // (h - d)
    if high - low > 100:
        return True  # unresolved here
    for p in range(low | 1, high + 1, 2):
        if gcd(a, p) == 1 and squarefree_possible(a * p, s * (p + 1), p + 2):
            return True
    return False

def visit(a, s, c):
    d = s // gcd(s, 8192 * a)
    options = [p for p in small if d % p == 0]
    if not options:
        options = [p for p in extra if d % p == 0]
    if not options:
        if c == LIMIT and not squarefree_possible(a, s):
            return 1
        raise ArithmeticError(("unresolved", a, s, c))
    # Any forced prime suffices. Pick the shortest exhaustive branch.
    branches = min((children(a, s, c, p) for p in options), key=len)
    return 1 + sum(visit(*state) for state in branches)

print(visit(1, 4097, 0))
```
