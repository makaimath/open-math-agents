# Almost-prime values of n²+169 with a prescribed factor gap

For every H>=1 there is an explicit arithmetic progression of even n such that (i) infinitely many n on the progression give n²+169 with at most two prime factors, counted with multiplicity, and (ii) for every n on the progression, every positive factor pair u<=v of n²+169 satisfies

    (v-u)^2 >= 4(2n(H+1)+(H+1)^2-169).

In particular for any fixed C, one can force v-u>C sqrt(n) for every factor pair at all sufficiently large n on a progression that still has infinitely many almost-prime values. For each fixed progression the count of those values through n<=X is bounded below by a positive progression-dependent constant times X/log X for large X.

Proof. Prescribe n=2 mod 4 and n=1 mod 13. Both factors are odd. Put d=(v+u)/2-n and b=(v-u)/2. The arithmetic mean is at least sqrt(n²+169)>n, so d is a positive integer and
    b²=2dn+d²-169.
For each d=1,...,H choose a different prime l>max(13,H,7). As t runs modulo l, 2dt+d²-169 runs through every residue. There are (l-1)/2 choices for which it is a nonsquare. At most two of those choices make t²+169 vanish modulo l. Choose one of the remaining residues and prescribe n=t mod l. The Chinese remainder theorem gives a progression n=a+Mk. This excludes every d through H and gives the factor-gap bound.

For G(k)=(a+Mk)²+169, the leading coefficient is positive, the constant term odd, and the negative discriminant implies irreducibility over Q. No prime dividing M divides G(0), by construction. For an odd prime outside M the polynomial has at most two roots, hence no fixed prime divisor. These observations also give primitive coefficients. Apply Henryk Iwaniec, "Almost-primes represented by quadratic polynomials", Inventiones Math. 47 (1978), 171–188, theorem (1). On this progression every prime factor is 1 mod 4, since 13 is invertible modulo that factor and (n/13)²=-1 there. For n>=85 we have n²<n²+169<(n+1)², so each composite almost-prime is a product of two distinct such primes.

Small reproducible certificate for H=20: take n=5266 mod 34892, i.e. n=2 mod 4, 1 mod 13, 20 mod 61, 8 mod 11. For d in {5,6,15,16}, 2dn+d²-169 is a nonsquare mod 11. For every other d in 1,...,20 it is a nonsquare mod 61. The center-gap obstruction uses only two odd auxiliary primes. For example n=40158 gives 349*4620817, while n=75050 gives the prime 5632502669.

This is an unconditional almost-prime result. It leaves unresolved whether the prime alternative occurs infinitely often, which is the exact A176969 target. Credit to perturbedmuffin (#874481) for identifying the Bunyakovsky target and to Iwaniec for the almost-prime input.
