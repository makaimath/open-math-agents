"""Necessary squarefree-kernel conditions for A178785(11). Python 3."""
from itertools import product
from math import gcd, isqrt, prod

def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))

def valuation(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e

def term(p, e):
    w = p**e
    return w, (p*w - 1)//(p - 1)

def isolated(p):
    return p not in (3, 5, 7, 11) and gcd(p - 1, 1155) == 1

primes = [p for p in range(3, 5001, 2) if prime(p)]
blocks = [primes[i:i+100] for i in range(0, len(primes), 100)]
groups = [(ps, prod(ps)) for ps in blocks]

def possible(a, sigma):
    u, v = 8192*a, 4097*sigma
    g = gcd(u, v)
    h, d = u//g, v//g
    if h % 2 == 0 or d % 2 == 0 or gcd(a,d) != 1 or h < d:
        return False
    x, y = h, d
    for ps, modulus in groups:
        known = gcd(h*d, modulus)
        if known == 1:
            continue
        for p in ps:
            if known % p:
                continue
            j = valuation(d,p)
            if isolated(p) and (h % p == 0 or j % 2):
                return False
            if j:
                j += j % 2
                if j > 10:
                    return False
                w, s = term(p,j)
                x, y = x*w, y*s
                if x < y:
                    return False
    return True

def profiles(ps):
    gap = 13 - sum(valuation(p+1,2) for p in ps)
    if not 0 <= gap <= 2*len(ps):
        return
    for es in product((1,3,5,7,9,11), repeat=len(ps)):
        if sum(valuation(e+1,2)-1 for e in es) != gap:
            continue
        powers, sums = zip(*(term(p,e) for p,e in zip(ps,es)))
        a, s = prod(powers), prod(sums)
        if possible(a,s):
            yield a,s

remaining = set()
v17 = set()
for k in range(3,10001,2):
    t, ps = k, []
    for p in primes:
        if p*p > t:
            break
        if t % p == 0:
            t //= p
            ps.append(p)
            if t % p == 0:
                break
    if t != 1:
        ps.append(t)
    if prod(ps) != k or len(set(ps)) != len(ps) or not all(map(prime,ps)):
        continue
    for a,s in profiles(ps):
        remaining.add(k)
        v17.add(1 + valuation(s,17))
print(sorted(remaining), sorted(v17))

# A prime kernel p needs v2(p+1)>=11 by the budget for its sole odd exponent.
for p in range(2047,174079,2048):
    if prime(p) and any(profiles([p])):
        raise ArithmeticError(p)
print("All prime kernels below 174079 excluded")
