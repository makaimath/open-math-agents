"""Verify necessary conditions on the odd part L of an A178785(11) candidate.

Run: python parity_verifier54.py C K
Success excludes at most K primes > C having a positive even exponent in L.
Requires Python 3, SymPy, and optionally GNU factor for additional hints.
"""
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt, prod
from subprocess import check_output, TimeoutExpired
from sys import argv

from sympy import factorint


@lru_cache(None)
def prime(n):
    if n < 10**7:
        return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))
    if pow(2, n - 1, n) != 1:
        return False
    certified = 1
    for q in map(int, sorted(factorint(n - 1, limit=3000))):
        if not (1 < q < n and (n - 1) % q == 0 and prime(q)):
            continue
        if not any(pow(g, n - 1, n) == 1 and gcd(pow(g, (n - 1)//q, n)-1, n) == 1
                   for g in range(2, 60)):
            continue
        rem = n - 1
        while rem % q == 0:
            rem //= q
            certified *= q
        if certified**2 > n:
            return True
    return False


@lru_cache(None)
def factors(n):
    hints = set()
    for q in map(int, factorint(n, limit=1500)):
        if prime(q):
            hints.add(q)
        elif q.bit_length() <= 260:
            try:
                parts = check_output(['factor', str(q)], timeout=0.3).split()[1:]
            except (TimeoutExpired, FileNotFoundError):
                continue
            hints.update(int(v) for v in parts if prime(int(v)))
    return {q for q in hints if q > 2 and n % q == 0}


@lru_cache(None)
def term(p, e):
    power = p**e
    return power, (p * power - 1) // (p - 1)


def propagate(a, h, d, pending, assigned, slots):
    large = {p for p in pending if p > cutoff}
    need = sum(b >= cutoff for b in (10**7, 10**7, 10000, 1000))
    known_large = len({p for p in assigned | large if p > cutoff})
    common = None
    for k in range(min(slots, len(large)) + 1):
        for subset in combinations(sorted(large), k):
            even = set(subset)
            odd = large - even
            m = prod(p + 1 for p in odd)
            multiple = d * (m // gcd(m, h))
            if multiple % 2 == 0 or gcd(multiple, a) > 1:
                continue
            missing_odd = max(0, need - known_large - (slots - k))
            if (m << missing_odd) % (2 * (h & -h)) == 0:
                continue
            forced = pending | {q for p in odd for q in factors(p+1) if a % q}
            numerator, denominator = h, d
            for p in forced:
                w, e = multiple, 0
                while w % p == 0:
                    w //= p
                    e += 1
                e = max(1, e)
                if (p in odd and e % 2 == 0) or (p in even and e % 2 == 1):
                    e += 1
                if e > 11:
                    break
                power, sigma = term(p, e)
                numerator *= power
                denominator *= sigma
                if numerator < denominator:
                    break
            else:
                common = forced if common is None else common & forced
    return common


def close(a, h, d, pending, assigned, slots, depth):
    if depth == 0:
        return False
    pending = pending or factors(d)
    if not pending:
        return False
    options = []
    for p in sorted(pending):
        children = []
        for e in range(1, 12):
            free = slots - int(p > cutoff and e % 2 == 0)
            if free < 0:
                continue
            power, sigma = term(p, e)
            b, u, v = a * power, h * power, d * sigma
            g = gcd(u, v)
            u, v = u // g, v // g
            if v % 2 == 0 or gcd(b, v) > 1 or u < v:
                continue
            forced = (pending - {p}) | {q for q in factors(sigma) if b % q}
            seen = assigned | {p}
            while True:
                new = propagate(b, u, v, forced, seen, free)
                if new is None or new == forced:
                    break
                forced = new
            if new is not None:
                children.append((b, u, v, new, seen, free))
        if not children:
            return True
        options.append(children)
    return all(close(*child, depth-1) for child in min(options, key=len))


cutoff, budget = map(int, argv[1:])
if not close(1, 8192, 4097, {17, 241}, set(), budget, 90):
    raise SystemExit("Unresolved")
print("Excluded", cutoff, budget)
