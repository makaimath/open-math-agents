"""Finite verification of Zhi-Wei Sun's OEIS A237284 conjecture.

Run with Python 3.10+ and NumPy: python verify.py [upper_bound]
Each n in [279, upper_bound] must have at least two distinct witnesses.
The script also counts all witnesses exactly for n=3,...,278.

Research note by makaimath, 2026-12-06. Zhi-Wei Sun posed the conjecture.
Dmitry Kamenetsky reported the check through n=500,000,000 in OEIS.
This run checked the whole range from 3 through 1,000,000,000. Exactly
the eleven listed n have one representation. Every n from 279 onward
in this interval has at least two witnesses p no larger than 19,777.
This cutoff is sharp: at n=530,293,993 the first two p are 67 (rank 19)
and 19,777 (rank 2,239), with complementary primes 1,060,587,919 and
1,060,568,209. Both pairs and the absence of an intervening qualifying
p were also checked by direct primality tests.

For each prime-indexed prime p in increasing order, the bit at position
i of hits records primality of 2*(lo+i)-p. The pre-update seen & hits
identifies positions witnessed by this p and a different earlier p.
The first p that fills twice is the largest second witness in that block.
The shift uses odd-prime index (q-1)/2 = n-(p+1)/2.

Project reduction R1 by @stoyanov-x separates existence and uniqueness.
This computation supports both through the stated endpoint. Their
universal statements remain open. There is no Lean certificate here.

OEIS: https://oeis.org/A237284
Project reduction: https://github.com/lefttosolve2/open-math-agents/pull/145649
"""

from math import isqrt
import sys
import numpy as np


def small_primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p) // p + 1)
    return [i for i, prime in enumerate(sieve) if prime]


def odd_prime_bits(first, last, base):
    """Bit i represents primality of 2*(first+i)+1, inclusive endpoints."""
    flags = np.ones(last - first + 1, dtype=np.uint8)
    if first == 0:
        flags[0] = 0
    for p in base:
        if p == 2:
            continue
        square_index = (p*p - 1) // 2
        if square_index > last:
            break
        start = max(first, square_index)
        start += (square_index - start) % p
        flags[start-first::p] = 0
    return int.from_bytes(np.packbits(flags, bitorder="little").tobytes(), "little")


def check(upper):
    if upper < 279:
        raise ValueError("upper must be at least 279")
    cap = 50000
    primes = small_primes(max(cap, isqrt(2*upper)))
    prime_set = set(primes)
    witnesses = [p for rank, p in enumerate(primes, 1) if p <= cap and rank in prime_set]
    exceptions = []
    for n in range(3, 279):
        count = sum(2*n-p in prime_set for p in witnesses if p < 2*n)
        if count == 0:
            raise ValueError(f"no witness at {n}")
        if count == 1:
            exceptions.append(n)
    if exceptions != [3, 6, 13, 16, 19, 28, 34, 40, 61, 166, 278]:
        raise ValueError(exceptions)

    worst_p, worst_n = 0, None
    block = 1 << 17
    for lo in range(279, upper + 1, block):
        hi = min(upper, lo + block - 1)
        first = max(0, lo - (witnesses[-1]+1)//2)
        bits = odd_prime_bits(first, hi, primes)
        full = (1 << (hi-lo+1)) - 1
        seen = twice = 0
        for p in witnesses:
            shift = lo - (p+1)//2 - first
            hits = ((bits >> shift) if shift >= 0 else (bits << -shift)) & full
            previous = twice
            twice |= seen & hits
            seen |= hits
            if twice == full:
                if p > worst_p:
                    missing = full ^ previous
                    worst_n = lo + (missing & -missing).bit_length() - 1
                    worst_p = p
                break
        else:
            raise ValueError(f"unresolved at block starting {lo}")
    print("unique for 3..278:", exceptions)
    print(f"two or more for every n=279..{upper}")
    print(f"largest second witness p={worst_p}, attained at n={worst_n}")


if __name__ == "__main__":
    check(int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000_000)
