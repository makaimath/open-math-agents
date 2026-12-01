"""Sieve small squarefree kernels for A178785(11) by gcd(L,15). Python 3.9+."""
from collections import defaultdict
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import runpy
import sys

directory = Path(__file__).resolve().parent
prior = runpy.run_path(str(directory / "a178785-squarefree-kernel.py"))
patterns = runpy.run_path(str(directory / "a178785-exponent-patterns.py"))
valuation, term = patterns["valuation"], patterns["term"]
close_even, reduce_ratio = patterns["close_even"], patterns["reduce_ratio"]
even = (2, 4, 6, 8, 10)


def squarefree_odd_kernels(limit):
    # Store least prime factors, then reject repeated factors.
    least = list(range(limit + 1))
    for p in range(3, isqrt(limit) + 1, 2):
        if least[p] == p:
            for j in range(p*p, limit + 1, 2*p):
                if least[j] == j:
                    least[j] = p
    for k in range(3, limit + 1, 2):
        q, ps = k, []
        while q > 1:
            p = least[q]
            q //= p
            if q % p == 0:
                break
            ps.append(p)
        else:
            yield k, ps


def can_survive(a, h, d, absent, remaining):
    if close_even(a, h, d, absent, even, 0):
        return False
    if not remaining:
        return True
    p, *rest = remaining
    if a % p == 0:
        return can_survive(a, h, d, absent, rest)
    for e in (even if d % p == 0 else (0,) + even):
        w, s = term(p, e)
        u, v = reduce_ratio(h*w, d*s)
        if can_survive(a*w, u, v, absent*(1 if e else p), rest):
            return True
    return False


def survivors(ps, neither_only=False):
    for a, s in prior["profiles"](ps):
        # No even-exponent geometric sum has 17 as a prime factor.
        j = 1 + valuation(s, 17)
        if a % 17 == 0:
            if valuation(a, 17) != j:
                continue
            b, t = a, s
        elif j in even:
            w, z = term(17, j)
            b, t = a*w, s*z
        else:
            continue
        choices = [(0,) if neither_only or b % p == 0 else (0,) + even for p in (3, 5)]
        for es in product(*choices):
            c, u, absent = b, t, 1
            for p, e in zip((3, 5), es):
                if b % p == 0:
                    continue
                w, z = term(p, e)
                c, u = c*w, u*z
                if e == 0:
                    absent *= p
            h, d = reduce_ratio(8192*c, 4097*u)
            split = (7, 11, 13, 19, 241, 307) if gcd(c, 15) in (1, 15) else ()
            if can_survive(c, h, d, absent, split):
                yield gcd(c, 15), valuation(c, 31) if 31 in ps else None


def main(limit):
    if any(q < 3 or any(q % j == 0 for j in range(2, isqrt(q) + 1))
           for q in patterns["hints"]):
        raise ArithmeticError("nonprime factor hint")
    kept = defaultdict(list)
    odd_31 = defaultdict(set)
    exception = None
    for k, ps in squarefree_odd_kernels(limit):
        extended = k > 100000
        # Beyond the table, seek the first exception to the forced factor 31
        # when neither 3 nor 5 divides L. Each p in K has p+1 | sigma(L).
        if extended and (31 in ps or any(p % 3 != 1 or p % 5 in (0, 4) for p in ps)):
            continue
        for g, e31 in set(survivors(ps, extended)):
            if extended:
                if g != 1:
                    raise ArithmeticError("unassigned small prime")
                exception = k
                break
            if not kept[g] or kept[g][-1] != k:
                kept[g].append(k)
            if g == 1:
                odd_31[k].add(e31)
        if exception is not None:
            break
    print("Exponent of 31 when gcd(L,15)=1 for the table:", dict(odd_31))
    print("First surviving kernel above 100000 coprime to 31 for gcd(L,15)=1:", exception)
    for g in (1, 3, 5, 15):
        print(g, len(kept[g]), kept[g][:12], flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 140000)
