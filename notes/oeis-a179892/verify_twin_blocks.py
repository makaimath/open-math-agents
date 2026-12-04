"""Exact finite check for OEIS A179892 using starts of disjoint twin pairs."""
from itertools import combinations
from math import isqrt
import numpy as np

limit = 100_000_000
last = (limit + 3) // 6
prime = np.ones(6 * last + 2, dtype=bool)
prime[:2] = False
for p in range(2, isqrt(len(prime)-1)+1):
    if prime[p]:
        prime[p*p::p] = False
twin = np.zeros(last+1, dtype=bool)
twin[1:] = prime[5:6*last:6] & prime[7:6*last+2:6]
starts = np.flatnonzero(twin)
bits = int.from_bytes(np.packbits(twin, bitorder="little").tobytes(), "little")

# Each entry i+j uses the smallest j available, allowing every k>j.
shifts = {}
for i, j in combinations(map(int, starts[:180]), 2):
    shifts[i+j] = min(shifts.get(i+j, j), j)
covered = 0
for idx,(shift,j) in enumerate(sorted(shifts.items()),1):
    covered |= (bits >> (j+1)) << (j+1+shift)
    if idx % 100 == 0:
        uncovered = ((1 << (last+1))-1) & ~covered
        if uncovered.bit_length() < 500: break
uncovered = ((1 << (last+1))-1) & ~covered
assert uncovered.bit_length() < 500, "remaining range exceeds direct-check budget"
holes = [s for s in range(uncovered.bit_length()) if (uncovered >> s) & 1]
print("shifts used",idx,"last index",last,"last missing",max(holes),"all missing indices",holes)
# Directly test the small residual range, including the exceptional twin (3,5).
members = sorted({int(p) for p in range(3,6*max(holes)+10) if prime[p] and (prime[p-2] or prime[p+2])})
cutoff=6*max(holes)+9
small={a+b+c for a,b,c in combinations(members,3) if a+b+c<=cutoff}
assert all(n in small for n in range(19,cutoff+1,2))
assert 6*last+3>=limit-1
print("directly verified through",cutoff,"all odd targets verified through",limit-1)
