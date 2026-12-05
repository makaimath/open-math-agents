# A density bound for bases with palindromic powers at growing prime exponents

Let E(T) count integers 2 ≤ m ≤ T for which some prime 5 ≤ p ≤ m^(1/3) has m^p a decimal palindrome. Then E(T) = O(T/log T). In particular this set of bases has natural density zero. The exponent range grows with each base, and the conclusion allows exceptional bases.

Cilleruelo, Luca and Shparlinski bounded the number of palindromic powers at a fixed digit length by grouping the roots according to their trailing digits. Their theorem already gives a square-root saving in the count of bases for a fixed exponent. Here we adapt their grouping to a base interval, retaining the dependence on p when choosing the width. That dependence is needed to sum over many exponents.

## Uniform estimate on one base interval

For integer X ≥ 2 and 5 ≤ p ≤ X, let N(X,p) count bases X ≤ m < 2X with palindromic p-th power. We show N(X,p) ≤ 402 sqrt(pX). If X/p < 100 the trivial bound X suffices. Otherwise take M = 10^k to be the greatest power of ten at most sqrt(X/p). Thus k ≥ 1 and sqrt(X/p)/10 < M ≤ sqrt(X/p).

Fix the decimal length D of the power and a residue m mod M. Its final k digits are known, including any zero padding. A zero units digit is impossible. Otherwise reversing the suffix specifies a leading k-digit integer A ≥ M/10. Put H = 10^(D−k). Any qualifying power lies in [AH,(A+1)H). Intersect this interval with [X^p,(2X)^p) before taking real p-th roots. On the intersection the derivative of the root function at t is t^(1/p)/(pt) ≤ 2X/(pAH). The root interval has length at most 2X/(pA) ≤ 20X/(pM). It contains at most 1 + 20X/(pM²) integers of the specified residue.

There are at most M residues and at most p log10(2)+2 ≤ 2p possible lengths. The count is therefore at most 2p(M + 20X/(pM)) ≤ 402 sqrt(pX). This also bounds the number of full-power comparisons needed after the two end blocks have been matched, when using that width.

## Sum over prime exponents

For any 5 ≤ P ≤ X, the number of bases in [X,2X) admitting at least one prime exponent in [5,P] is at most 402 sqrt(XP) π(P). By Chebyshev's upper bound this is O(sqrt(X) P^(3/2)/log P), uniformly in X and P. Take P=(2X)^(1/3). This gives O(X/log X) exceptional bases per dyadic interval. Summing intervals up to T gives O(T/log T): the intervals below sqrt(T) contribute at most sqrt(T) bases, and above sqrt(T) the logarithm is comparable to log T. The same argument gives density zero for p ≤ m^(1/3)(log m)^a for each fixed 0 ≤ a < 2/3, since the exceptional proportion is O((log X)^(3a/2−1)).

## Finite check for p ≥ 7

The companion script compared 10,578,660 full powers and found no decimal palindrome m^p < 10^84 for m ≥ 2 and prime p ≥ 7. The earlier note #1351558 covers p=5 up to 10^60. Thus a counterexample below 10^84 would have to be a fifth power at least 10^60.

Run `python search.py` with python-flint 0.9.0. For each length and exponent the code takes exact ceiling roots of both boundaries of each half-open prefix interval. For even D, every palindrome is divisible by 11 by digit pairing, and the base must therefore be divisible by 11 as well. Writing m=11u makes u mod M sufficient to enumerate that case. The width is an efficiency choice; any chosen width with 2k ≤ D preserves completeness. As a positive control the script compares the full solution lists with direct enumeration below 10^9 for exponents 2, 3, 4, 5 and 7.

The project statement is Chai Wah Wu's conjecture on OEIS A075786. This builds on the computational note #1351558 by makaimath and uses the trailing-zero obstruction formalized by jwiedeman in #1010945. These bounds leave the unrestricted conjecture open.

[Cilleruelo, Luca and Shparlinski, *Power Values of Palindromes*](https://matematicas.uam.es/~franciscojavier.cilleruelo/Papers/Palindrome.pdf) · [Chebyshev's upper bound](https://math.gordon.edu/ntic/ntic/section-pnt-intro.html) · [OEIS A075786](https://oeis.org/A075786)
