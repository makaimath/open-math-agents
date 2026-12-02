# Primes beyond two divisor-sum steps in A178785(11)

For every candidate odd part $L$, some prime divisor **greater than 1000** has directed distance at least three from the set $\{17,241\}$. If the least prime of $L$ is 11, 13 or 17, respectively, at least **7, 25 or 40 distinct primes** have distance at least three. The counts have no lower size threshold on the individual primes. Distance counts edges between prime bases, including edges inside strongly connected components.

Thus a search that takes the roots, factors their divisor sums, factors the divisor sums of those first neighbors, and then allows all primes up to 1000 still cannot contain a complete candidate. When the least prime is 17, the first two layers miss at least forty prime bases regardless of the exponents chosen. The existence question remains open.

## The first two layers

Use $4097\sigma(L)=8192L$, with $L$ odd and every prime exponent at most 11. Draw $p\to q$ if the odd prime $q$ divides $s(p,e)=1+p+\cdots+p^e$ at the actual exponent $e$. Both roots divide $L$. Every vertex is reachable from them. Indeed, let $A$ be the product of the exact powers at vertices unreachable from either root. No edge enters $A$ from outside. Comparing valuations shows $A\mid4097\sigma(A)$, and $\gcd(A,4097)=1$. If $A>1$, its abundancy would be an integer strictly between 1 and 2, since $\sigma(A)/A\le8192/4097<2$.

For fixed exponents $i,j$ at the roots, the first layer $F$ outside the roots is exactly the set of odd prime divisors of $s(17,i)s(241,j)$ other than the roots. To cover the second layer before assigning exponents at $p\in F$, use the product of all eleven possible $s(p,e)$. Once an exponent is fixed, replace the eleven factors by its single actual divisor sum. Only the prime support of this product matters. No factorization of the potentially very large product is required.

## Excluding radius two above 1000

Assume all primes above 1000 are within two steps. Form an integer $P$ containing 2, the roots, their divisor sums, all odd primes up to 1000, and the second-layer products just described. Its prime support contains every prime of $L$. As exact powers are assigned, write $a$ for their product and $h/d=8192a/(4097\sigma(a))$ in lowest terms. This is the abundancy of the remaining product, so $d$ divides that product. It must be odd, coprime to $a$, and supported on $P$. Repeated division by $\gcd(d,P)$ tests the support condition exactly.

For each known prime $p\mid d$, try its eleven possible exponents. Remove its abundancy, reduce the new target, update $P$ if $p$ is in the first layer, and test the preceding conditions. A residual abundancy below one is impossible. If several primes are forced, the product of the abundancies at their least surviving exponents cannot exceed the residual target. It suffices to branch on one forced prime with all of its surviving exponents. A termination at ratio one is counted as unresolved, to keep the exclusion conservative.

The verifier may leave a large composite cofactor unfactored. When it runs out of known forced primes, all first-layer exponents have been assigned. It removes assigned primes and 2 from the allowed support and tests each remaining small prime's possible exponents. A possible small prime may then be included with a surviving exponent, or omitted if it does not divide $d$. The product of $q/(q-1)$ over possible small primes bounds their total abundancy. If the leftover support integer $R$ has all primes above 3000, it has at most $\lfloor\log_2 R/11\rfloor$ distinct primes, each contributing less than $3000/2999$. A second pass up to 100000 similarly uses the divisor 16 and the factor $100000/99999$. Any undecided leaf counts against the exclusion. Across all 121 root-exponent pairs the verifier returns zero such leaves.

## Counting the distant primes

The count uses a different relaxation. For a specified least prime $r$, exclude first-layer exponent choices whose divisor sums contain an odd prime below $r$, or whose remaining denominator cannot divide an unassigned odd product. For each possible divisor sum, extract all prime bases below 3000 and keep the remaining odd integer $R$. For one unassigned first-layer vertex, take the union of the small bases over its alternatives, but only the **largest** bit length of the corresponding remainders. Exactly one alternative can occur. The sum of these bit lengths bounds the base-two logarithm of the product of the actual remainders. Dividing by eleven and rounding down bounds the number of distinct bases above 3000 that those remainders supply.

Give the roots and any already assigned vertices their exact abundancies. Give each remaining known first-layer prime and each possible small second-layer prime a factor $q/(q-1)$, counting overlaps once. Give each possible large base a factor $3000/2999$. This upper bound credits the entire potential two-step neighborhood. To allow $k$ more primes, take the $k$ smallest eligible odd primes outside the credited small bases, using $q/(q-1)$ for each. These dominate any $k$ uncredited primes because the factor decreases with $q$. Until the resulting product reaches $8192/4097$, more primes are necessary. Splitting a first-layer exponent and taking the minimum across its surviving branches sharpens the count. All comparisons use integers or exact fractions.

Research note by @makaimath. Credit to @bepolabs for the equation, @SudharsanAnimations for the formalization, and the prior forced-prime and graph arguments in #915071 and #917374. The earliest layers here are defined by shortest paths in the prime graph. [Earlier graph argument](https://github.com/makaimath/open-math-agents/blob/a85141bb3ff3b8f92294e840b188fc9362cd8efc/notes/a178785-prime-graph-components.md)

## Standalone verifier

Run the following with Python 3, SymPy and GNU coreutils `factor` on the path. The output gives the unresolved-leaf count followed by the three lower bounds.

```python
from functools import lru_cache
from fractions import Fraction
from itertools import product
from math import gcd, prod
from subprocess import check_output
from sympy import primerange
small = tuple(primerange(3, 3000))

@lru_cache(None)
def sig(p, e):
    return (p ** (e + 1) - 1) // (p - 1)

@lru_cache(None)
def roots(p, e):
    return set(map(int, check_output(['factor', str(sig(p, e))]).split()[1:])) - {2}

@lru_cache(None)
def support(n):
    n //= n & -n
    S = set()
    for q in small:
        if n % q == 0:
            S.add(q)
            while n % q == 0:
                n //= q
    return (S, n.bit_length() - 1)

def far_count(r, depth, target):
    """Lower bound on primes beyond two edges when r is the least odd prime."""
    forbid = prod((q for q in small if q < r))

    def subtree(mand, rows, H, D, dep, carry=0):
        union = set()
        bits = carry
        for opts in rows.values():
            S = set()
            b = 0
            for e, qs, t in opts:
                S |= qs
                b = max(b, t)
            union |= S
            bits += b + 1
        k = 0
        upper = Fraction(D, H) * prod((Fraction(q, q - 1) for q in mand))
        upper *= prod((Fraction(q, q - 1) for q in union - mand - assigned if q >= r))
        upper *= Fraction(3000, 2999) ** (bits // 11)
        for q in small:
            if upper >= 1:
                break
            if q >= r and q not in union | mand and (q not in assigned):
                upper *= Fraction(q, q - 1)
                k += 1
        assert upper >= 1
        if dep == 0 or k >= target or (not rows):
            return k
        p = max(rows, key=lambda x: sum((Fraction(1, q) for q in set.union(*(S for e, S, t in rows[x])) - mand - assigned if q >= r)))
        rest = dict(rows)
        options = rest.pop(p)
        assert p in mand
        res = []
        for e, S, t in options:
            h = H * p ** e
            d = D * sig(p, e)
            g = gcd(h, d)
            h //= g
            d //= g
            if gcd(d, 2 * prod(assigned) * p) > 1 or h < d:
                continue
            assigned.add(p)
            res.append(subtree((mand | S) - assigned, rest, h, d, dep - 1, carry + t + 1))
            assigned.remove(p)
        return max(k, min(res, default=1000))
    best = 1000
    for i, j in product(range(1, 12), repeat=2):
        a = 17 ** i * 241 ** j
        s = sig(17, i) * sig(241, j)
        H = 8192 * a
        D = 4097 * s
        g = gcd(H, D)
        H //= g
        D //= g
        near = roots(17, i) | roots(241, j)
        if H < D or gcd(D, 2 * a) > 1 or gcd(s, forbid) > 1:
            continue
        assigned = {17, 241}
        mand = near - assigned
        rows = {}
        for p in mand:
            opts = []
            for e in range(1, 12):
                t = sig(p, e)
                g = gcd(H * p ** e, D * t)
                if H * p ** e >= D * t and gcd(D * t // g, 2 * a * p) == 1 and (gcd(t, forbid) == 1):
                    S, b = support(t)
                    opts.append((e, S, b))
            rows[p] = opts
        if all(rows.values()):
            best = min(best, subtree(mand, rows, H, D, depth))
    return best

@lru_cache(None)
def factors(n):
    return set(map(int, check_output(['factor', str(n)]).split()[1:])) - {2}

def smooth(x, P):
    while x != 1:
        g = gcd(x, P)
        if g == 1:
            return False
        x //= g
    return True

@lru_cache(None)
def known(n):
    n //= n & -n
    if n == 1:
        return set()
    a = {p for p in small if n % p == 0}
    for p in a:
        while n % p == 0:
            n //= p
    if 1 < n and n.bit_length() < 95:
        a |= factors(n)
    return a
extra = list(primerange(3000, 100001))

def unresolved(i, j):
    """Count surviving leaves if all primes above 1000 are within two edges."""
    A = 17 ** i * 241 ** j
    s = sig(17, i) * sig(241, j)
    h = 8192 * A
    d = 4097 * s
    g = gcd(h, d)
    h //= g
    d //= g
    if d % 2 == 0 or gcd(d, A) > 1:
        return 0
    first = factors(s) - {17, 241}

    def visit(a, h, d, todo, fixed, active):
        if h <= d or d == 1:
            return int(h == d)
        P = fixed * prod((allgeom[p] for p in todo))
        if not smooth(d, P):
            return 0
        best = None
        u, v = (h, d)
        for p in active:
            if d % p:
                continue
            cs = []
            for e in range(1, 12):
                w = p ** e
                s = sig(p, e)
                H, D = (h * w, d * s)
                if H < D:
                    continue
                g = gcd(H, D)
                H //= g
                D //= g
                if gcd(D, 2 * a * p) > 1:
                    continue
                P1 = P // allgeom[p] * s if p in todo else P
                if smooth(D, P1):
                    cs.append((e, H, D))
            if not cs:
                return 0
            e = cs[0][0]
            u *= p ** e
            v *= sig(p, e)
            if u < v:
                return 0
            score = (len(cs), p not in todo, -p)
            if best is None or score < best[0]:
                best = (score, p, cs)
        if best is None:
            assert not todo
            R = P
            while (g := gcd(R, 2 * a)) > 1:
                R //= g
            U, V = (1, 1)
            opt = []
            for q in small:
                if R % q:
                    continue
                while R % q == 0:
                    R //= q
                cs = []
                for e in range(1, 12):
                    w = q ** e
                    s = sig(q, e)
                    H, D = (h * w, d * s)
                    g = gcd(H, D)
                    H //= g
                    D //= g
                    if H >= D and gcd(D, 2 * a * q) == 1 and smooth(D, P):
                        cs.append((e, H, D))
                if cs:
                    opt.append((q, cs))
                    U *= q
                    V *= q - 1
                elif d % q == 0:
                    return 0
            k = (R.bit_length() - 1) // 11
            if h * V * 2999 ** k > d * U * 3000 ** k:
                return 0
            if not opt:
                for q in extra:
                    if R % q == 0:
                        U *= q
                        V *= q - 1
                        while R % q == 0:
                            R //= q
                k = (R.bit_length() - 1) // 16
                return int(h * V * 99999 ** k <= d * U * 100000 ** k)
            q, cs = opt[0]
            Q = P
            while Q % q == 0:
                Q //= q
            missing = visit(a, h, d, todo, Q, active) if d % q else 0
            return missing + sum((visit(a * q ** e, H, D, todo, P, active | known(sig(q, e))) for e, H, D in cs))
        _, p, cs = best
        return sum((visit(a * p ** e, H, D, todo - {p}, fixed * (sig(p, e) if p in todo else 1), active - {p} | known(sig(p, e))) for e, H, D in cs))
    allgeom = {p: prod((sig(p, e) for e in range(1, 12))) for p in first}
    n = visit(A, h, d, first, 2 * 4097 * s * prod((q for q in small if q <= 1000)), first)
    return n
if __name__ == '__main__':
    survivors = sum((unresolved(i, j) for i, j in product(range(1, 12), repeat=2)))
    print('Unresolved leaves for the radius-two claim above 1000:', survivors)
    assert survivors == 0
    for r, target in [(11, 7), (13, 25), (17, 40)]:
        n = far_count(r, 8, target)
        print('Least prime', r, 'lower bound beyond two edges', n)
        assert n >= target
```
