"""Exact outer-digit sieve for prime powers. Python 3.11+; standard library."""
import sys
from math import isqrt

WIDTH = 12
PRECISION = 32
CAP = 10**PRECISION
MOD = 10**WIDTH


def prime_flags(limit):
    flags = bytearray([1]) * (limit + 1)
    flags[:2] = bytes(2)
    for q in range(2, isqrt(limit) + 1):
        if flags[q]:
            flags[q*q::q] = bytes((limit-q*q)//q + 1)
    return flags


def scan(m, flags, first):
    # m**n lies in [lo, hi] times a common, implicit power of ten.
    lo = hi = 1
    tail = 1
    count = full = 0
    hits = []
    for n in range(1, len(flags)):
        lo *= m
        hi *= m
        while hi >= CAP:
            lo //= 10
            hi = (hi + 9) // 10
        tail = (tail * m) % MOD
        if n < first or not flags[n]:
            continue
        count += 1
        if tail % 10 == 0:
            continue
        lower = str(lo)
        upper = str(hi)
        if len(lower) == len(upper) and len(lower) >= WIDTH:
            wanted = str(tail).zfill(WIDTH)[::-1]
            if not lower[:WIDTH] <= wanted <= upper[:WIDTH]:
                continue
        full += 1
        decimal = str(m**n)
        if decimal == decimal[::-1]:
            hits.append(n)
    return count, full, hits


if __name__ == "__main__":
    sys.set_int_max_str_digits(0)
    small = prime_flags(150)
    for base in range(2, 100):
        hits = scan(base, small, 2)[2]
        expected = [p for p in range(2, 151) if small[p]
                    and str(base**p) == str(base**p)[::-1]]
        assert hits == expected
    flags = prime_flags(1000000)
    total = full = 0
    for base in range(2, 100):
        count, exact, hits = scan(base, flags, 5)
        if hits:
            raise RuntimeError((base, hits))
        total += count
        full += exact
    print(f"{total} base/exponent pairs, {full} full comparisons, zero palindromes")
