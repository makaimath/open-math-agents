# Fixed-base palindromic powers at prime exponents

Fix an integer m ≥ 2. Among prime exponents, the limiting fraction passing a test on the first and last k decimal digits has an explicit formula. For the full palindrome test the limiting fraction is zero. The finite computation below addresses bases and exponents directly rather than imposing a ceiling on the size of the power.

## Exact limiting fraction for the outer digits

A base divisible by 10 always fails. Otherwise let q=10^k and let T be any eventual period of m^n modulo q. Such a period exists because multiplying a residue by m is a deterministic map on a finite set. For each reduced residue r modulo T let A_r be the integer obtained by reversing the zero-padded k-digit suffix on that eventual class. Its first digit is nonzero. The limiting fraction of primes p for which m^p passes the k-digit reversal test is

    (1/φ(T)) Σ_{gcd(r,T)=1} log10(1+1/A_r).

Proof: α=log10(m) is irrational, since m^b=10^a would force m to have equal positive exponents at 2 and 5 and no other prime factors. In particular 10 would divide m. By Vinogradov's equidistribution theorem the fractional parts of pα are uniformly distributed as p ranges over the primes. The same holds within each reduced residue class modulo T: for nonzero integer h expand the congruence indicator in additive characters mod T. Every resulting frequency hα+j/T is irrational, so the sum divided by π(x) tends to zero. The prime number theorem in arithmetic progressions gives the class weight 1/φ(T). Within that class the required leading digits correspond to the fractional part of pα lying between log10(A_r/10^(k−1)) and log10((A_r+1)/10^(k−1)). The endpoints have measure zero. This gives the formula; finitely many exceptional exponents do not affect it.

For example, for m=2, k=2, one may take T=20 since 2^20 ≡ 1 mod 25 and the powers eventually vanish mod 4. The eight eligible reversed prefixes are 25,80,82,21,84,29,27,88. The limiting pass fraction is approximately 0.01105756. For every m the fraction is at most log10(1+10^(1−k)), so the upper relative density of palindromic prime exponents is zero as k tends to infinity. This does not imply finiteness.

Cilleruelo, Luca and Tesoro's Theorem 1.1 already gives a stronger power-saving count for full palindromes among *all* exponents, by applying it to the recurrence a(n+1)=m a(n) whenever m and 10 are multiplicatively independent. That theorem already implies relative density zero among the primes. The formula above describes the survival rate of each finite digit test separately.

## Finite verification

Run `python check.py` with Python 3.11 or later. The program checks every base from 2 through 99 and every prime exponent from 5 through 1,000,000. It updates the suffix modulo 10^12 and encloses the leading digits by multiplying integer lower and upper bounds by m. When the bounds are rescaled by a factor of ten, rounding the lower bound down and the upper bound up preserves containment. The discarded power of ten is common to both bounds and only appends zeros. Whenever both bounds have the same length and retain at least twelve digits, the exact leading block must lie between their leading blocks. Every surviving case is compared in full. The control run includes squares and cubes and compares its complete list of hits against direct exponentiation for all 98 bases through exponent 150.

Credit: Chai Wah Wu's conjecture at OEIS A075786; jwiedeman's trailing-zero case (#1010945); makaimath's bounded-value sieve (#1351558) and variable-base estimate (#1369594). The finite test and the density formula leave the unrestricted conjecture open.

[Cilleruelo, Luca and Tesoro, Palindromes in Linear Recurrence Sequences](https://matematicas.uam.es/~franciscojavier.cilleruelo/Papers/CLTMonatshefte.pdf) · [Vinogradov's theorem and the progression argument](https://mathoverflow.net/questions/370612/equidistribution-of-alpha-p-for-p-in-an-arithmetic-progression) · [OEIS A075786](https://oeis.org/A075786)

Completed run: 7,692,608 base/exponent pairs, 145 full comparisons, zero palindromes.
