"""Search decimal palindromic powers by matching a suffix to a leading interval."""
from math import isqrt
from flint import fmpz


def root(n, p):
    return int(fmpz(n).root(p))


def search(digits, p):
    high = 10**digits
    first = max(2, root(high // 10 - 1, p) + 1)
    last = root(high - 1, p)
    count = 0
    solutions = []
    # For large bases each extra suffix digit trades more roots for fewer powers.
    width = min(5, digits // 2, max(0, len(str(last)) // 2))
    modulus = 10**width
    if last < first:
        return count, solutions
    for residue in range(modulus):
        lo, hi = first, last
        if width:
            suffix = pow(residue, p, modulus)
            if suffix % 10 == 0:
                continue
            prefix = int(str(suffix).zfill(width)[::-1])
            scale = 10**(digits - width)
            lo = max(lo, root(prefix * scale - 1, p) + 1)
            hi = min(hi, root((prefix + 1) * scale - 1, p))
        base = lo + (residue - lo) % modulus
        step = modulus
        if digits % 2 == 0:
            base += modulus * ((-base * pow(modulus, -1, 11)) % 11)
            step *= 11
        for m in range(base, hi + 1, step):
            count += 1
            value = str(m**p)
            if value == value[::-1]:
                solutions.append((m, p))
    return count, solutions


if __name__ == "__main__":
    # Compare the whole search, including length transitions, with direct enumeration.
    for p in (2, 3, 4, 5, 7):
        found = sorted(pair for d in range(1, 9) for pair in search(d, p)[1])
        expected = [(m, p) for m in range(2, root(10**8-1, p)+1)
                    if str(m**p) == str(m**p)[::-1]]
        assert found == expected
    checked = 0
    for p in range(5, (10**60 - 1).bit_length()):
        if any(p % i == 0 for i in range(2, isqrt(p) + 1)):
            continue
        for d in range(1, 61):
            count, hits = search(d, p)
            if hits:
                raise RuntimeError(hits)
            checked += count
        print(f"Finished exponent {p}, cumulative candidates {checked}", flush=True)
