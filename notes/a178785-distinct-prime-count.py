"""Distinct-prime bounds for A178785(11). Usage: python count.py N [small]."""
from functools import lru_cache
from math import gcd, isqrt, prod
import sys
C = 50000 if len(sys.argv) > 2 else 200000
sieve = bytearray([1]) * (C + 1)
for p in range(2, isqrt(C) + 1):
    if sieve[p]:
        sieve[p * p::p] = bytes((C - p * p) // p + 1)
primes = [p for p in range(2, C + 1) if sieve[p]]
blocks = [primes[i:i + 128] for i in range(0, len(primes), 128)]
groups = [(block, prod(block)) for block in blocks]

@lru_cache(None)
def factors(n):
    out = set()
    r = n
    for block, M in groups:
        if block[0] ** 2 > r:
            break
        g = gcd(r, M)
        if g == 1:
            continue
        for p in block:
            if g % p == 0:
                out.add(p)
                g //= p
                while r % p == 0:
                    r //= p
                if g == 1:
                    break
    if 1 < r <= C * C:
        out.add(r)
    return out - {2}

@lru_cache(None)
def term(p, e):
    w = p ** e
    return (w, (p * w - 1) // (p - 1))

@lru_cache(None)
def suppliers(p, e):
    s = term(p, e)[1]
    G = set()
    for j in range(2, e + 2):
        if (e + 1) % j == 0:
            t = term(p, j - 1)[1]
            G.update(factors(t))
            G.update(factors(s // t))
    return G
from bisect import bisect_left
N = int(sys.argv[1])
even_only = len(sys.argv) > 2
nodes = 0

@lru_cache(None)
def pieces(p, e):
    n = e + 1
    cycl = {}
    for i in range(1, n + 1):
        if n % i == 0:
            cycl[i] = (p ** i - 1) // prod((t for j, t in cycl.items() if i % j == 0))
    return list(cycl.values())[1:]

def chunks(a, t, A):
    parts = [t] if t > 1 else []
    for p in A:
        w = a
        e = 0
        while w % p == 0:
            w //= p
            e += 1
        for x in pieces(p, e):
            temp = []
            for v in parts:
                g = gcd(v, x)
                v //= g
                while (f := gcd(v, g)) > 1:
                    v //= f
                    g *= f
                if g > 1:
                    temp.append(g)
                if v > 1:
                    temp.append(v)
            parts = temp
    return parts
from sympy import integer_nthroot

@lru_cache(None)
def candidate_root(z):
    for e in range(11, 0, -1):
        p, ok = integer_nthroot(z, e)
        if ok:
            return int(p) if pow(2, p - 1, p) == 1 else None

def feasible(a, h, d, F, A):
    if h < d or d % 2 == 0 or gcd(a, d) > 1:
        return False
    slots = N - len(A) - len(F)
    if slots < 0:
        return False
    t = d
    u = h
    v = d
    hh = h
    dd = d
    for p in F:
        j = 0
        while t % p == 0:
            j += 1
            t //= p
        assert j > 0
        if even_only:
            j += j % 2
        if j > 11:
            return False
        w, s = term(p, j)
        u *= w
        v *= s
        hh *= p - 1
        dd *= p
        if u < v:
            return False
    if t > 1:
        parts = chunks(a, t, A)
        if sum((1 if candidate_root(z) else 2 for z in parts)) > slots:
            return False
    if hh <= dd:
        return True
    if u <= v:
        return False
    lower = max(3, (u - 1) // (u - v))
    allp = A | F
    bounds = []
    for i, b in enumerate([10 ** 7, 10 ** 7, 10000, 1000], 1):
        if sum((p > b for p in allp)) + len(bounds) < i:
            bounds.append(b + 1)
    if len(bounds) > slots:
        return False
    idx = bisect_left(primes, lower)
    for _ in range(slots - len(bounds)):
        while idx < len(primes) and primes[idx] in allp:
            idx += 1
        bounds.append(primes[idx] if idx < len(primes) else max(C + 1, lower))
        idx += 1
    for b in bounds:
        z = max(b, lower)
        hh *= z - 1
        dd *= z
    return hh <= dd

def close(a, h, d, F, A):
    global nodes
    nodes += 1
    if not feasible(a, h, d, F, A):
        return True
    t = d
    for p in F:
        while t % p == 0:
            t //= p
    parts = chunks(a, t, A)
    if parts and sum((1 if candidate_root(z) else 2 for z in parts)) + len(F) + len(A) == N:
        F = F | {candidate_root(z) for z in parts if candidate_root(z)}
    if len(A) == N - 1 and h > d:
        from sympy import integer_nthroot
        for e in range(1, 12):
            p, exact = integer_nthroot(d, e)
            if exact and p > 1 and (term(p, e)[1] == h):
                return False
        return True
    if not F and d > 1:
        F = factors(d)
    if not F:
        if h == d:
            return False
        m = N - len(A)
        for b in [30, 100, 500, 2000, 10000, 50000]:
            Q = []
            for i, r in enumerate([10 ** 7, 10 ** 7, 10000, 1000], 1):
                if sum((p > r for p in A)) + len(Q) < i:
                    Q.append(max(b, r + 1))
            if len(Q) > m:
                return True
            Q += [b] * (m - len(Q))
            if h * prod((q - 1 for q in Q)) > d * prod(Q):
                break
        else:
            return False
        choices = [p for p in primes if 2 < p <= b and a % p and (h * p >= d * (p + 1))]
    else:
        choices = sorted(F)
    opts = []
    for p in choices:
        cs = []
        for e in range(2, 11, 2) if even_only else range(1, 12):
            w, s = term(p, e)
            b = a * w
            u = h * w
            v = d * s
            g = gcd(u, v)
            u //= g
            v //= g
            if v % 2 == 0 or gcd(b, v) > 1 or u < v:
                continue
            G = F - {p} | {q for q in suppliers(p, e) if b % q}
            z = (b, u, v, G, A | {p})
            if feasible(*z):
                cs.append(z)
        if F and (not cs):
            return True
        opts.append(cs)
    todo = min(opts, key=len) if F else (z for cs in opts for z in cs)
    return all((close(*z) for z in todo))
from itertools import product

def small_kernels():
    for k in (2821, 4011, 5921, 6303, 7189, 7657, 8953, 9331, 9373):
        ps = [p for p in primes if k % p == 0]
        assert prod(ps) == k
        for es in product(range(1, 12, 2), repeat=len(ps)):
            a, s = (17 ** 2, 307)
            for p, e in zip(ps, es):
                w, z = term(p, e)
                a *= w
                s *= z
            h, d = (8192 * a, 4097 * s)
            g = gcd(h, d)
            h //= g
            d //= g
            if h % 2 == 0 or d % 2 == 0 or h < d or (gcd(a, d) > 1):
                continue
            if not close(a, h, d, factors(d), set(ps) | {17}):
                print('Unresolved kernel', k, es, flush=True)
                return False
    return True
excluded = small_kernels() if even_only else close(1, 8192, 4097, {17, 241}, set())
if not excluded:
    raise SystemExit('Unresolved')
print('Excluded', N, 'small kernels' if even_only else 'all kernels', nodes)
