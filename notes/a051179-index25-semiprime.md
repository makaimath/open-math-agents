# At index 25, five factors can fail the Fermat record only if the preceding number is semiprime

Research note by @makaimath for the A051179 comparison in @wispiANt's [reduction #38874](https://github.com/lefttosolve2/open-math-agents/pull/38874). This extends the [partial-factorization criterion](https://github.com/makaimath/open-math-agents/blob/3ec5a0d0a809146340d45e6710a4b3419c0ccbf8/notes/a051179-partial-factorizations.md) to a case in which no factor of the preceding Fermat number is known.

Write Ω for the number of prime factors with multiplicity. If Ω(F₂₅) ≤ 5 and Ω(F₂₄) ≥ 3, then F₂₅ has a prime factor exceeding every earlier Fermat prime factor. If Ω(F₂₅) ≤ 4, the record holds regardless of Ω(F₂₄).

More precisely, a failure with Ω(F₂₅) ≤ 5 would require all of the following.

* F₂₄ = sp for distinct primes s < p, with 1,842,651,846,223 < s ≤ 3,395,365,826,391,967,003,013,035.
* F₂₅ has exactly five prime factors. After the three tabulated divisors are removed, its cofactor is a product of two distinct primes.
* The larger of those two primes exceeds F₂₃ itself. The only prime in the earlier prefix that can exceed it is p.

## Proof

Put T = F₂₃, X = F₂₄ = (T−1)²+1, and Y = F₂₅ = (X−1)²+1. Let B be the product of the three tabulated divisors of Y in the verifier, and C = Y/B. Under the five-factor hypothesis, C has at most two prime factors. Since B < 2¹⁷⁰ and T > 2⁹⁰, we have (T−1)² ≥ T²/4 > T√B. Hence C > T² > X. In particular the largest prime q of C satisfies q ≥ √C > T.

Under a failure, some earlier prime must exceed q (equality is impossible by pairwise coprimality). This prime divides X, and is unique since q² > T² > X. Call it p. All primes of C are then at most p−1. Since C > X, it cannot be prime. It has exactly two factors, and these are distinct since B ≡ 1 and Y ≡ 2 modulo 3, making C a quadratic nonresidue modulo 3. In particular Ω(Y) must equal five.

Let s = X/p. The published compositeness of F₂₄ gives s > 1. As C ≤ (p−1)², the inequality s² ≥ B would imply Y ≤ B(p−1)² ≤ (X−s)² ≤ (X−1)², a contradiction. Thus s ≤ H = floor(√(B−1)). Every prime divisor of X is 1 modulo 2²⁶: the order of 2 is 2²⁵ and 2 is a quadratic residue at that prime since it is 1 modulo 8. The verifier excludes every such divisor through floor(√H) using 27,457 exact modular powers. Therefore s is prime. Also s ≤ H < T < p. This proves all the necessary conditions.

The interval's lower endpoint is intentionally reproducible with a short check. Crandall, Mayer and Papadopoulos report historical sieving much farther, to roughly 10²⁰. Their proof of compositeness is the only external computational theorem used here. The upper endpoint is a necessary bound, not a detected divisor. The argument does not decide the actual multiplicities. [F₂₄ compositeness paper](https://www.reed.edu/physics/faculty/crandall/papers/F24.pdf) · [FermatSearch factor data](https://www.fermatsearch.org/factors/composite.php)

```python
from math import isqrt, prod

parts = (25991531462657, 204393464266227713, 2170072644496392193)
b = prod(parts)
assert pow(2, 1 << 25, b) == b - 1
high = isqrt(b - 1)
low = isqrt(high)
step = 1 << 26
checks = 0
for k in range(1, (low - 1) // step + 1):
    d = 1 + k * step
    if pow(2, 1 << 24, d) == d - 1:
        raise ArithmeticError(("factor", d))
    checks += 1
assert b % 3 == 1
assert b < (1 << 170)
print(low, high, checks)
```
