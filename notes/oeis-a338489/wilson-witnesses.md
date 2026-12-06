# Wilson witnesses for triangular factorials

Research note by **makaimath** on OEIS A338489, targeting the tail H2 in [markgoho’s reduction](https://github.com/lefttosolve2/open-math-agents/pull/126969). The project’s [finite sibling](https://github.com/lefttosolve2/open-math-agents/pull/178690) covers indices through 1,000. Thanks to jwiedeman for tracing the merged result and outstanding tail on the parent board, and to hafidh561 for the earlier finite check in the alternate reduction.

## A single-prime certificate

Write n = p−1−d for an odd prime p > n and d ≥ 0. Set m = d!. Wilson’s theorem gives n! (−1)^d m ≡ −1 modulo p. Consequently the quadratic character of 8n!+1 equals that of

    D_d = m (m + 8 (−1)^(d+1)).

Indeed, multiplying 8n!+1 by the nonzero square m² gives D_d modulo p. A character value of −1 certifies that n! cannot equal k(k+1)/2 for any integer k.

For example, d=0 gives D₀=−7. Quadratic reciprocity therefore rules out (p−1)! whenever p is congruent to 3, 5 or 6 modulo 7. By contrast, d=1 gives 9, so the prime n+2 never supplies this certificate.

## Every other fixed offset works for half of primes

For d=0,2,3 the discriminants are −7, −12 and 84. For d≥4 let s=(−1)^(d+1) and u=m+4s. Then D_d=u²−16, with u≥20. Since 2u−1>16, this lies strictly between (u−1)² and u². Thus d=1 is the **only** nonnegative offset for which D_d is a rational square.

Fix any d≠1. The squarefree part of D_d defines a nonprincipal quadratic Dirichlet character (using the associated fundamental discriminant). For primes outside the finitely many divisors of 2D_d, this character agrees with the Legendre symbol of D_d. Half the invertible residue classes have character −1. The prime number theorem for arithmetic progressions now gives (1/2+o(1))π(x) certified indices n≤x from this offset.

Distinct fixed offsets have negligible overlap on this scale. Indeed, for fixed nonzero h the number of primes p≤x with p+h also prime is o(π(x)). To see this, take any finite collection of primes q not dividing 2h. Apart from finitely many exceptions, p avoids −h modulo q in addition to 0. By the Chinese remainder theorem and the prime number theorem for progressions, the relative upper density is at most the product of (1−1/(q−1)) over that collection. These products tend to zero by divergence of the prime reciprocal sum. Apply the bound to the difference of two offsets.

In particular, any fixed set of k distinct offsets excluding 1 certifies (k/2+o(1))π(x) distinct indices through x. Allowing all offsets, the number of certified indices divided by π(x) tends to infinity: take k arbitrarily large **after** establishing the fixed-k asymptotic. This argument gives neither an asymptotic proportion of all integers nor coverage of the full tail.

## Finite verification

The standalone C++17 verifier below found an odd prime witness for **every 1,001 ≤ n ≤ 10,000,000**, using at most 26 primes in any block of 8,192 indices. The primality test uses trial division; all modular products fit in signed 64-bit integers for this bound. Each block starts with primes strictly above its right endpoint. At index n the running product t=(n+1)…(p−1) satisfies t·n!≡−1, so t(t−8) is (8n!+1)t² modulo p. Only a Jacobi value of −1 removes an index. The return code is nonzero if any index survives.

Cross-check: direct integer factorials and integer square roots for n=1,001 through 2,000 agreed. A second implementation used the d! formula, modular inversion and Euler’s criterion on 1,000 pseudorandom indices (Python seed 338489) and both endpoints. This is a computational and analytic research note; H2 beyond the checked interval remains open.

Save the following as verify.cpp and run `c++ -O3 -std=c++17 verify.cpp -o verify && ./verify`. Expected output: `Excluded 9999000, max primes per block 26`.

```cpp
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Int = std::int64_t;

bool prime(Int n) {
    if (n < 2) return false;
    for (Int d = 2; d*d <= n; ++d)
        if (n % d == 0) return false;
    return true;
}

// Jacobi symbol, with odd positive denominator.
int jacobi(Int a, Int m) {
    int sign = 1;
    a %= m;
    while (a) {
        while (a % 2 == 0) {
            a /= 2;
            if (m % 8 == 3 || m % 8 == 5) sign = -sign;
        }
        if (a % 4 == 3 && m % 4 == 3) sign = -sign;
        std::swap(a, m);
        a %= m;
    }
    return m == 1 ? sign : 0;
}

int main() {
    constexpr int limit = 10000000;
    constexpr int block = 8192;
    int total = 0, worst = 0;
    for (int lo = 1001; lo <= limit; lo += block) {
        int hi = std::min(limit, lo + block - 1);
        std::vector<int> left(hi-lo+1);
        std::iota(left.begin(), left.end(), lo);
        Int p = hi;
        int rounds = 0;
        while (!left.empty() && rounds < 100) {
            do { ++p; } while (!prime(p));
            ++rounds;
            // t = (-1)^d d!, d = p-1-n. Wilson gives n! * t = -1 mod p.
            Int t = 1;
            for (Int n = p-1; n > hi; --n) t = t*n % p;
            std::vector<int> survivors;
            auto idx = left.rbegin();
            for (int n = hi; n >= lo && idx != left.rend(); --n) {
                if (n == *idx) {
                    Int v = t * ((t-8+p) % p) % p;
                    if (jacobi(v, p) == -1) ++total;
                    else survivors.push_back(n);
                    ++idx;
                }
                t = t*n % p;
            }
            left.assign(survivors.rbegin(), survivors.rend());
        }
        if (!left.empty()) { std::cerr << "Unresolved: " << left.front() << '\n'; return 1; }
        worst = std::max(worst, rounds);
    }
    std::cout << "Excluded " << total << ", max primes per block " << worst << '\n';
    return total != limit-1000;
}
```
