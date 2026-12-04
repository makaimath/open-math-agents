# Verifying gaps in A234569 with a subsequence

Positive-witness reduction for Sun's Fibonacci-type gap conjecture. After fixing the first six actual terms, it suffices to construct ANY unbounded increasing subsequence of genuine terms satisfying z<x+y on successive triples starting with terms 5,6,7. Conversely the full sequence, if it satisfies the registered conjecture, supplies such a subsequence. This removes the requirement to exclude intervening partition primes. A finite chain ending at B certifies all the same inequalities with a(n+1)<=B.

Proof: insert a missing term v between y and z, at or after the sixth term y. If the old neighbors are x,y,z,w, the replacement triples satisfy v<z<x+y, z<x+y<y+v, and w<y+z<v+z. At the right endpoint omit the triple involving w. All other required inequalities stay true. Fill each finite prefix up to its fixed chain endpoint by repeated insertion; for an unbounded chain every required triple lies in such a prefix. Keeping the initial six terms fixed preserves the n>5 indexing.

Independent finite check. Exhaustive testing through 499 gives first terms 3,5,7,37,367,499. Append just these 13 positive witnesses: 659,1087,1297,2137,3169,4457,7459,9293,16249,23203,34667,39971,61751. I checked p and P(p-1) for each using python-flint 0.9.0, fmpz(p).is_prime() and fmpz(p-1).partitions_p().is_prime(), and checked every required chain inequality. This proves the finite gap assertion through endpoint 61751 computationally, even if the intervening list is incomplete.

For the full 113-entry OEIS table the shortest such subsequence, fixing the six initial terms and the last entry, has 30 entries. Beyond the initial six one choice is 659,1087,1297,2137,3169,4457,7459,9293,16249,23203,34667,56383,72661,127081,188843,315467,345923,641419,874847,1454239,1936397,3373427,3914699,7282153. This longer certificate is conditional on membership of its selected entries. To reproduce the minimum, start a shortest-path search at pair (5,6), costing six witnesses. Move (i,j) to (j,k) for each k>j with b[k]<b[i]+b[j], at cost one. Minimize over states ending at index 113. The pair retains precisely the two values needed for the next inequality.

Credit: Zhi-Wei Sun for the conjecture and OEIS table; gblacher2 for the formal statement; perturbedmuffin #836008 for the comparison across the listed terms. The existence of an unbounded witness chain remains open.

## Reproduce the finite check

```python
from flint import fmpz

chain = [3,5,7,37,367,499,659,1087,1297,2137,3169,4457,7459,9293,16249,23203,34667,39971,61751]

def is_term(p):
    return fmpz(p).is_prime() and fmpz(p-1).partitions_p().is_prime()

assert [p for p in range(2,500) if is_term(p)] == chain[:6]
assert all(is_term(p) for p in chain[6:])
assert all(z < x+y for x,y,z in zip(chain[4:],chain[5:],chain[6:]))
```
