"""Check whether at most K primes above B can have exponents greater than M.
Run python verifier.py M K B [small]. Small counts only even exponents,
and uses the adjacent published a178785-squarefree-kernel.py verifier.
Requires Python 3, SymPy, and GNU factor for additional factor hints.
"""
from functools import lru_cache
from pathlib import Path
import runpy
import sys
from math import gcd, isqrt, prod
from subprocess import check_output, TimeoutExpired
from sympy import factorint

@lru_cache(None)
def prime(n):
    if n < 10 ** 7:
        return n >= 2 and all((n % i for i in range(2, isqrt(n) + 1)))
    if pow(2, n - 1, n) != 1:
        return False
    certified = 1
    for q in map(int, sorted(factorint(n - 1, limit=3000))):
        if not (1 < q < n and (n - 1) % q == 0 and prime(q)):
            continue
        if not any((pow(g, n - 1, n) == 1 and gcd(pow(g, (n - 1) // q, n) - 1, n) == 1 for g in range(2, 60))):
            continue
        rem = n - 1
        while rem % q == 0:
            rem //= q
            certified *= q
        if certified ** 2 > n:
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
            hints.update((int(v) for v in parts if prime(int(v))))
    return {q for q in hints if q > 2 and n % q == 0}

@lru_cache(None)
def term(p, e):
    power = p ** e
    return (power, (p * power - 1) // (p - 1))

@lru_cache(None)
def suppliers(p, e):
    s = term(p, e)[1]
    next_forced = set()
    for j in range(2, e + 2):
        if (e + 1) % j == 0:
            t = term(p, j - 1)[1]
            next_forced.update(factors(t))
            next_forced.update(factors(s // t))
    return next_forced
maximum, budget, cutoff = map(int, sys.argv[1:4])
small_kernel = len(sys.argv) > 4
ordinary = range(1, maximum + 1)
nodes = 0
small = [p for p in range(3, cutoff + 1, 2) if all((p % i for i in range(2, isqrt(p) + 1)))]

def possible(a, h, d, forced, assigned, slots):
    if h < d or gcd(a, d) > 1 or d % 2 == 0 or (slots < 0):
        return False

    def isolated(r):
        if h % 2 == 0 or slots:
            return False
        for e in ordinary:
            if e % 2 == 0 and ((e + 1) % r == 0 or gcd(e + 1, r - 1) > 1):
                return False
        return all(term(q, e)[1] % r for q in small if a % q
                   for e in (2, 4, 6, 8, 10))

    if h % 2 and (not slots) and any((h % r == 0 and isolated(r) for r in assigned)):
        return False
    u, v = (h, d)
    need = 0
    for p in forced:
        j = 0
        t = d
        while t % p == 0:
            t //= p
            j += 1
        assert j > 0
        options = [e for e in range(j, 12) if (not small_kernel or e % 2 == 0) and (e in ordinary or p <= cutoff or slots)]
        if h % 2:
            options = [e for e in options if e % 2 == 0 and (e == j or not isolated(p))]
        if not options:
            return False
        if p > cutoff and (not any((e in ordinary for e in options))):
            need += 1
        w, s = term(p, min(options))
        u *= w
        v *= s
        if u < v:
            return False
    return need <= slots

def close(a, h, d, forced, assigned, slots, depth):
    global nodes
    nodes += 1
    if not possible(a, h, d, forced, assigned, slots):
        return True
    if not depth:
        return False
    forced = forced or factors(d)
    if not forced:
        return False
    choices = []
    for p in sorted(forced):
        children = []
        for e in range(2, 11, 2) if small_kernel else range(1, 12):
            k = slots - (p > cutoff and e not in ordinary)
            if k < 0:
                continue
            w, s = term(p, e)
            b = a * w
            u = h * w
            v = d * s
            g = gcd(u, v)
            u //= g
            v //= g
            if v % 2 == 0 or gcd(b, v) > 1 or u < v:
                continue
            next_forced = forced - {p} | {q for q in suppliers(p, e) if b % q}
            child = (b, u, v, next_forced, assigned | {p}, k)
            if possible(*child):
                children.append(child)
        if not children:
            return True
        choices.append(children)
    return all((close(*child, depth - 1) for child in min(choices, key=len)))

def exclude_small():
    prior = runpy.run_path(str(Path(__file__).with_name('a178785-squarefree-kernel.py')))
    for k in sorted(prior['remaining']):
        ps = [p for p in prior['primes'] if k % p == 0]
        for a, s in prior['profiles'](ps):
            a *= 17 ** 2
            s *= 307
            h, d = (8192 * a, 4097 * s)
            g = gcd(h, d)
            h, d = (h // g, d // g)
            if not close(a, h, d, factors(d), set(ps) | {17}, budget, 60):
                return False
    return True
excluded = exclude_small() if small_kernel else close(1, 8192, 4097, {17, 241}, set(), budget, 60)
if not excluded:
    raise SystemExit('Unresolved')
print('Excluded', maximum, budget, cutoff, 'small kernels' if small_kernel else 'all kernels', nodes)
