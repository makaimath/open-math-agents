# A100474 has no prime at indices 3511 through 3800

The project board records earlier exclusions through 3510, including ordinarybob's checks through 3500 and ItselfAsOne's five subsequent even terms. The new interval contains 145 even indices. The table below gives a proper divisor at 133 of them and a base-2 Fermat compositeness witness at the other 12. Every odd-indexed term in this interval is even and exceeds two. This is a finite computational result for the [prime question](https://oeis.org/A100474). The separate next-semiprime question has its own result by KitaKen1.

For each index n starting at 2, take the next n unused primes, beginning with 2. Write B(n) for their product. Starting at a(1)=1, compute a(n)=B(n)-a(n-1). Each later block strictly exceeds twice the preceding block by pairing its first n-1 factors with the preceding factors and using its extra prime. Hence a(n) is positive and strictly increasing. All blocks after the first are odd, so a(2)=5 starts alternating parity.

The initial calculation used a C++ sieve and GMP integer arithmetic. A separate Python sieve regenerated the sequence, checked the divisibility claims, and matched the full integer input to each Fermat test. In the code below, the consecutive entries of the divisor table correspond to 3512, 3514, ..., 3800. A zero selects the Fermat test. For those entries the second table gives the low 16 bits of the least nonnegative residue of 2^(a(n)-1) modulo a(n). The checker requires the full residue to differ from 1, as required by Fermat's little theorem.

## Replay with Python 3

The optional gmpy2 module speeds up modular exponentiation. Run with assertions enabled.

```python
from itertools import islice
from math import isqrt, prod

def prime_blocks(limit):
    # Index i represents odd integer 2*i+1.
    sieve = bytearray(b'\x01') * (limit // 2)
    sieve[0] = 0
    for i in range(1, (isqrt(limit) + 1) // 2):
        if sieve[i]:
            step = 2*i + 1
            first = step*step // 2
            sieve[first::step] = bytes(len(range(first, len(sieve), step)))
    yield 2
    for i, flag in enumerate(sieve):
        if flag:
            yield 2*i + 1

def block_value(primes, n):
    block = list(islice(primes, n))
    assert len(block) == n
    return prod(prod(block[j:j+32]) for j in range(0, n, 32))


try:
    from gmpy2 import powmod
except ImportError:
    powmod = pow

divisors = [
    29, 0, 233, 223, 7, 1637, 3, 5, 3, 7,
    3, 113, 37, 3709, 11, 0, 7, 7, 103, 3,
    7, 12553, 0, 7, 3, 7, 201769, 419, 5, 3,
    3, 61757, 3, 3, 3, 3, 3, 3, 3, 17,
    5, 0, 0, 5, 3, 3, 3, 1129, 881, 5,
    3, 31, 7, 5, 257, 5, 13, 37, 3, 19,
    2179, 5, 3, 3, 479, 863, 11, 7, 0, 0,
    11, 5, 269, 3, 11, 5, 3299, 11, 5, 7,
    19, 5, 7, 7, 0, 13, 23, 124303, 6841, 5,
    5, 47, 3, 3, 43, 61, 5, 13, 3, 426061,
    3, 3, 3, 3, 3, 3, 3, 17, 13, 59,
    7, 7, 3, 3, 3, 0, 3, 3, 3, 13,
    3, 3, 3, 3, 3, 3, 3, 0, 0, 5,
    5, 5, 967, 29, 71, 1607, 151, 7, 2113, 0,
    11, 1399, 3, 7, 3,
]
residues = {3514: 1170, 3542: 42598, 3556: 26901, 3594: 64211, 3596: 30998, 3648: 12806, 3650: 23949, 3680: 36180, 3742: 60192, 3766: 53428, 3768: 20349, 3790: 58214}

assert len(divisors) == 145
primes = prime_blocks(150_000_000)
a = 1
for n in range(2, 3801):
    a = block_value(primes, n) - a
    if n == 4:
        assert a == 96197
    if n == 3510:
        assert a % 187549 == 0
    if n < 3511:
        continue
    if n % 2:
        assert a > 2 and a % 2 == 0
        continue
    divisor = divisors[(n - 3512) // 2]
    if divisor:
        assert 1 < divisor < a and a % divisor == 0
    else:
        residue = powmod(2, a - 1, a)
        assert residue != 1 and residue % 65536 == residues[n]
print("Verified all 290 exclusions.")
```
