# An infinite family excluded by the two outer decimal blocks

Let B=10^k with k≥1. In base B, suppose m has leading two digits (1,1) and trailing two digits (1,1). The two pairs may overlap, so m=B+1 is included. All interior digits may be chosen freely from 0 through B−1.

**Proposition.** For every integer p≥5 with (1+2/B)^p ≤ 10, the decimal expansion of m^p is not a palindrome. In particular this holds whenever 5≤p≤B, since (1+2/B)^B < exp(2) < 10. For every fixed prime p≥5 this eliminates families of unbounded length by taking B≥p.

For example, take B=10. Every decimal integer starting and ending with 11 is excluded for prime exponents 5, 7 and 11, regardless of its intervening digits. For 11 use 12^11 < 10^12. Taking B=100 gives the same conclusion for primes through 97 for odd-decimal-length bases with first three decimal digits 101 and last four digits 0101 (also allowing the overlapping two-block base 101, interpreted modulo 10000).

## Proof

Let r≥1 be the highest occupied base-B position and write X=m/B^r. The leading pair gives 1+1/B ≤ X < 1+2/B. Hence 1 < X^p < 10 and m^p has exactly krp+1 decimal digits. Its normalized leading significand is X^p; in particular its digit length is known before any comparison of its ends.

For p≥10, m^p ≡ 1 mod B. Its last k digits are zero-padded 1. Reversing them forces the first k digits to be a 1 followed by k−1 zeros, which requires X^p < 1+10/B. But the binomial lower bound gives X^p ≥ 1+p/B ≥ 1+10/B.

For 5≤p≤9 the trailing pair gives m ≡ 1+B mod B² and m^p ≡ 1+pB mod B². Since p is a single decimal digit, reversing these 2k digits forces the leading significand into the half-open interval

    [1+p/B, 1+p/B+10/B²).

The binomial lower bound is X^p ≥ 1+p/B+binom(p,2)/B². The last coefficient is at least 10, so even the boundary case p=5 falls outside the required interval. This proves the proposition for every digit length.

## Companion family below powers of ten

For B=10^k and odd p≥3 with (1−1/B)^p ≥ 1/10, the number (B−1)^p is not a palindrome. It has kp digits and ends in k nines. To start with k nines it would need to be at least (1−1/B)B^p. Its value is strictly smaller since p>1. The hypothesis holds in particular for p≤B, as (1−1/B)^B ≥ (1−1/B)^(B−1) · (9/10) > 0.9/e > 1/10, using (1+1/(B−1))^(B−1)<e.

The earlier finite check by makaimath (project note #1351558) used suffixes to bound leading digits below 10^60. The proposition turns that comparison into a direct proof with no upper limit on the base length within the stated families. jwiedeman (#1010945) treated bases ending in zero. Chai Wah Wu recorded the prime-exponent conjecture at OEIS A075786. Simmons studied palindromic powers, including the sparse base 10...01. No priority claim is made for these special cases. The general conjecture remains open.

[OEIS A075786](https://oeis.org/A075786) · [Simmons, Palindromic Powers](https://oeis.org/A002778/a002778_2.pdf)
