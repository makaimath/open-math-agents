"""Check two necessary conditions for OEIS A178785(11), using Python 3.9+.

Run beside a178785-squarefree-kernel.py for the bounded-kernel computation.
All arithmetic and all primality certificates are checked with Python integers.
"""
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
import runpy


def valuation(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


@lru_cache(None)
def term(p, e):
    power = p**e
    return power, (p * power - 1) // (p - 1)


def reduce_ratio(h, d):
    g = gcd(h, d)
    return h // g, d // g


LIMIT = 50000
sieve = bytearray([1]) * (LIMIT + 1)
for p in range(2, isqrt(LIMIT) + 1):
    if sieve[p]:
        sieve[p*p::p] = bytes((LIMIT - p*p) // p + 1)
primes = [p for p in range(2, LIMIT + 1) if sieve[p]]
blocks = [primes[i:i+128] for i in range(0, len(primes), 128)]
groups = [(block, prod(block)) for block in blocks]
hints = [603510799, 947684519, 1546150189, 3117376319, 2141993519227, 3937230404603, 18944890940537]


@lru_cache(None)
def factors(n):
    """Return a possibly incomplete set of certified odd prime factors."""
    found = set()
    r = n
    for block, modulus in groups:
        if block[0]**2 > r:
            break
        g = gcd(r, modulus)
        if g == 1:
            continue
        for p in block:
            if g % p == 0:
                found.add(p)
                g //= p
                while r % p == 0:
                    r //= p
                if g == 1:
                    break
    if 1 < r <= LIMIT**2:
        found.add(r)
    return (found - {2}) | {q for q in hints if n % q == 0}


@lru_cache(None)
def suppliers(p, e):
    # Split the geometric sum at divisors of e+1 for better partial factoring.
    sigma = term(p, e)[1]
    known = set()
    for j in range(2, e + 2):
        if (e + 1) % j == 0:
            s = term(p, j - 1)[1]
            known.update(factors(s), factors(sigma // s))
    return known


def budget_exceeded(a, h, d, assigned, odd, even):
    ell = {2: 3, 4: 5, 6: 7, 8: 3, 10: 11}[even]
    parts = []
    for p in sorted(assigned):
        if valuation(a, p) != even:
            continue
        z = gcd(d, term(p, even)[1])
        z //= ell**valuation(z, ell)
        for part in parts:
            while (g := gcd(part, z)) > 1:
                z //= g
        if z > 1:
            parts.append(z)
    allowance = valuation(h, ell)
    if ell not in assigned:
        allowance += max(odd, even) - valuation(d, ell)
    return len(parts) > (valuation(h, 2) // valuation(odd + 1, 2)
                         + allowance // valuation(even + 1, ell))


def isolated(p, exponents):
    # With sigma(R) odd, only even exponents can supply a factor p.
    return all((e + 1) % p and gcd(e + 1, p - 1) == 1
               for e in exponents if e % 2 == 0)


def check_pair(exponents):
    even = next((e for e in exponents if e % 2 == 0), None)
    odd = next(e for e in exponents if e % 2 == 1)

    def possible(a, h, d, forced, assigned):
        if h < d or gcd(a, d) > 1 or d % 2 == 0:
            return False
        if even and budget_exceeded(a, h, d, assigned, odd, even):
            return False
        if h % 2 and any(h % r == 0 and isolated(r, exponents) for r in assigned):
            return False
        u, v = h, d
        for p in forced:
            j = valuation(d, p)
            if j == 0:
                raise ArithmeticError("Prime marked forced does not divide denominator")
            options = [e for e in exponents if e >= j]
            if h % 2:
                options = [e for e in options if e % 2 == 0 and
                           (e == j or not isolated(p, exponents))]
            if not options:
                return False
            w, s = term(p, min(options))
            u, v = u*w, v*s
            if u < v:
                return False
        return True

    def close(a, h, d, forced, assigned, depth):
        if not possible(a, h, d, forced, assigned):
            return True
        if not depth:
            return False
        choices = []
        for p in sorted(forced or factors(d)):
            children = []
            for e in exponents:
                w, s = term(p, e)
                b = a*w
                u, v = reduce_ratio(h*w, d*s)
                next_forced = (forced - {p}) | {q for q in suppliers(p, e) if b % q}
                child = (b, u, v, next_forced, assigned | {p})
                if possible(*child):
                    children.append(child)
            if not children:
                return True
            choices.append(children)
        return bool(choices) and all(close(*child, depth-1)
                                     for child in min(choices, key=len))

    return close(1, 8192, 4097, {17, 241}, set(), 60)


def close_even(a, h, d, absent, allowed, depth, singles_left=12):
    """Given all odd-exponent powers assigned, rule out the remaining R."""
    if h < d or h % 2 == 0 or d % 2 == 0 or gcd(d, a*absent) > 1:
        return True
    if any(isolated(p, allowed) for p in factors(h)):
        return True
    domains = {p: {e for e in allowed if e >= valuation(d, p)} for p in factors(d)}
    while True:
        if any(not es for es in domains.values()):
            return True
        common = {p: gcd(*(term(p, e)[1] for e in es)) for p, es in domains.items()}
        m = prod(common.values())
        required = d * (m // gcd(h, m))
        if gcd(required, a*absent) > 1:
            return True
        new = {q for c in common.values() for q in factors(c)
               if a % q and absent % q} - domains.keys()
        if new:
            domains.update({q: set(allowed) for q in new})
            continue
        u, v = h, d
        for p, es in domains.items():
            w, s = term(p, min(es))
            u, v = u*w, v*s
        if u < v:
            return True
        changed = False
        for p, es in domains.items():
            w0, s0 = term(p, min(es))
            for e in tuple(es):
                w, s = term(p, e)
                den = d * (m // common[p]) * s
                num = h*w
                if (valuation(required, p) > e or
                    gcd(den // gcd(den, num), a*p*absent) > 1 or
                    u*s0*w < v*s*w0):
                    es.remove(e)
                    changed = True
        if not changed:
            break
    exact = [(p, next(iter(es))) for p, es in domains.items() if len(es) == 1]
    if exact and singles_left:
        for p, e in exact:
            w, s = term(p, e)
            a, h, d = a*w, h*w, d*s
        h, d = reduce_ratio(h, d)
        return close_even(a, h, d, absent, allowed, depth, singles_left-1)
    if depth:
        for p in sorted(domains, key=lambda p: (len(domains[p]), p)):
            for e in sorted(domains[p]):
                w, s = term(p, e)
                u, v = reduce_ratio(h*w, d*s)
                if not close_even(a*w, u, v, absent, allowed, depth-1):
                    break
            else:
                return True
    return False


def check_kernel(k, allowed, prior):
    def visit(a, h, d, absent, left):
        if close_even(a, h, d, absent, allowed, 0):
            return True
        if not left:
            return close_even(a, h, d, absent, allowed, 2)
        p, *rest = left
        if a % p == 0:
            return visit(a, h, d, absent, rest)
        for e in ((0,) + allowed if d % p else allowed):
            w, s = term(p, e)
            u, v = reduce_ratio(h*w, d*s)
            if not visit(a*w, u, v, absent*(1 if e else p), rest):
                return False
        return True

    ps = [p for p in primes if k % p == 0]
    for a, sigma in prior['profiles'](ps):
        # Prior kernel computation forces exactly 17^2. An odd-exponent
        # prime (including 3 or 5 when in k) is already assigned in a.
        b = a * 17**2
        h, d = reduce_ratio(8192*b, 4097*sigma*307)
        if not visit(b, h, d, 1, [3, 5, 7, 241, 307, 11]):
            return False
    return True


if __name__ == '__main__':
    for p in hints:
        if p < 3 or any(p % j == 0 for j in range(2, isqrt(p) + 1)):
            raise ArithmeticError(('nonprime hint', p))
    for pair in combinations(range(1, 12), 2):
        if any(e % 2 for e in pair) and not check_pair(pair):
            raise ArithmeticError(('unresolved pair', pair))
    print('All 45 pairs containing an odd exponent excluded.', flush=True)
    prior = runpy.run_path(str(Path(__file__).with_name('a178785-squarefree-kernel.py')))
    for allowed in [(2, 4, 8), (2, 6, 8, 10)]:
        for k in sorted(prior['remaining']):
            if not check_kernel(k, allowed, prior):
                raise ArithmeticError(('unresolved kernel', k, allowed))
        print('Excluded even-exponent set', allowed, 'for all nine kernels.', flush=True)
