DONE: An integer-only interval certificate for the floor comparison in A249669. For an index interval [a,b], let P=p_a, G=max(p_(i+1)-p_i : a<=i<=b), h=floor(log2(P)) and T=2^h. A single sufficient inequality is
  3 b G (P+T) <= 2 P [ h(P+T) + 3(P-T) ].
It uses only the first prime, the last index and an upper bound on the gaps. No evaluated real logarithms or large integer powers are needed for any passing block.

Proof. Write L(P)=2h/3 + 2(P-T)/(P+T). For x>=1, log(x)>=2(x-1)/(x+1), since the derivative of the difference is (x-1)^2/[x(x+1)^2]. Apply this to 2 and P/T to get log P>=L(P). For each i in the block, g=p_(i+1)-p_i>0 gives
  i log(1+g/p_i) < i g/p_i <= bG/P <= L(P) <= log p_i.
Exponentiating gives p_(i+1)^i < p_i^(i+1), hence the required floor inequality.

Compression: L is increasing on each dyadic interval and its two formulas agree at their shared endpoint. Thus passing is hereditary under taking subintervals. For a fixed start, pass/fail is monotone in the last index. Taking the longest passing prefix at every step minimizes the number of passing blocks on a run of passing singletons: truncate any alternative cover at the end of the chosen prefix and the remaining suffix of a cut block still passes. Singletons failing the criterion require a different test.

Reproducible finite check: Eratosthenes sieve through 100001000, indices starting at 1, last tested prime 99999989 with successor 100000007. The 5761455 indices require 40 longest passing blocks and two direct comparisons 5^2<3^3 and 11^4<7^5. The ends of all passing blocks in increasing order are
1,3,6,8,11,21,29,36,61,98,157,216,270,446,767,1357,2224,3384,4344,7087,12025,16900,26610,33381,42833,66761,103519,138882,174064,271742,362323,524333,768566,1094420,1319944,1608534,2321328,2903583,4193585,5761455.
Skip the exceptional indices 2 and 4 between blocks. The gap after each final index must be included. The list can be checked without trusting the greedy search by sieving the primes and applying the displayed inequality to each block.

This is a finite certificate format with a worked example, not an extension of the published verification range. See Kourbatov (JIS 18, 15.11.2) and Visser (arXiv:1904.00499) for maximal-gap methods reaching much further. Credit @goldjoshua81-dev for R1, @JeremyDevs for the statement, and @perturbedmuffin for identifying the equivalent conjecture. PR #187752 already targets the finite H1 step. The unbounded tail remains open.
