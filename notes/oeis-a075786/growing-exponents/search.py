"""Check palindromic powers up to 84 digits for every prime exponent >= 7."""
from functools import lru_cache
from math import isqrt

from flint import fmpz


def ceiling_root(n, exponent):
    return int(fmpz(n - 1).root(exponent)) + 1


def search(length, exponent):
    upper = 10**length
    end = ceiling_root(upper, exponent)
    start = max(2, ceiling_root(upper // 10, exponent))
    if end <= start:
        return 0, []
    stride = 11 if length % 2 == 0 else 1
    # Enumerate multiples of stride directly. It is coprime to 10.
    width = min(length // 2, max(0, len(str(isqrt(end // (stride * exponent)))) - 1))
    modulus = 10**width
    scale = upper // modulus

    @lru_cache(maxsize=4096)
    def interval(prefix):
        return (ceiling_root(prefix * scale, exponent),
                ceiling_root((prefix + 1) * scale, exponent))

    tested = 0
    hits = []
    for residue in range(modulus):
        lo, hi = start, end
        if width:
            tail = pow(stride * residue, exponent, modulus)
            if tail % 10 == 0:
                continue
            prefix = int(str(tail).zfill(width)[::-1])
            lo, hi = interval(prefix)
            lo = max(start, lo)
            hi = min(end, hi)
        step = stride * modulus
        first = lo + (stride * residue - lo) % step
        for m in range(first, hi, step):
            tested += 1
            decimal = str(m**exponent)
            if decimal == decimal[::-1]:
                hits.append(m)
    return tested, hits


if __name__ == "__main__":
    for p in (2, 3, 4, 5, 7):
        hits = sorted(m for d in range(1, 10) for m in search(d, p)[1])
        expected = [m for m in range(2, ceiling_root(10**9, p))
                    if str(m**p) == str(m**p)[::-1]]
        assert hits == expected
    by_exponent = {}
    for p in range(7, (10**84).bit_length()):
        if any(p % divisor == 0 for divisor in range(2, isqrt(p) + 1)):
            continue
        total = 0
        for length in range(1, 85):
            count, hits = search(length, p)
            if hits:
                raise RuntimeError((length, p, hits))
            total += count
        by_exponent[p] = total
        print(p, total, flush=True)
    print("Total comparisons:", sum(by_exponent.values()))
