# Counting full odd parts for A178785(11)

Let $C(X)$ count odd integers $L\le X$ with every prime exponent at most 11 and $4097\sigma(L)=8192L$. Here $X$ bounds $L$ itself. Define $\lambda>1$ by $\sum_{j=1}^5\lambda^{-j}=1$. Then
$$
\log(1+C(X))\le \left(\tfrac12\log\lambda+o(1)\right)\frac{\log X}{\log\log X},
\qquad \tfrac12\log\lambda=0.337987346\ldots .
$$
There is also a uniform finite completion bound: fixing the product of all full prime powers of **even** exponent leaves at most **15,765,820** possible odd parts $L$, regardless of size.

Wirsing's general bound for the number of integers of prescribed rational abundancy already gives the order $\exp(O(\log X/\log\log X))$. The points here are an elementary encoding with an explicit leading upper constant for this target and the finite completion bound. [Discussion of Wirsing's theorem](https://math.dartmouth.edu/~carlp/KozekLucaPollackPomeranceIJNTv4.pdf)

## The exponent sequence determines the primes

Start with $a=1$, and let each extension multiply $a$ by one exact prime power from $L$. For $R=L/a$, reduce
$$
h/d=8192a/(4097\sigma(a))=\sigma(R)/R.
$$
Since $\gcd(a,R)=1$, this identity follows from multiplicativity, and $d\mid R$. Whenever $R>1$, its abundancy is strictly greater than 1 and at most $8192/4097<2$. Thus $d>1$ at every unfinished step. Choose its least prime factor $p$. It must be new and divide $R$. Only the exponent $e$ of $p$ needs to be recorded. Replace $a$ by $ap^e$, then repeat. At ratio 1 the process terminates. No valid terminal sequence can be a proper prefix of another. Invalid sequences can be discarded, and each valid sequence specifies a unique $L$.

## Number of exponent sequences under a size bound

Let $m=\Omega(L)$ count prime factors with multiplicity. List the factors in nondecreasing order. Since each prime occurs at most eleven times, the $i$th entry is at least $i/11$. Hence $L\ge m!/11^m$. Stirling's estimate gives, uniformly for $L\le X$,
$$
m\le (1+o(1))\frac{\log X}{\log\log X}.
$$
Each odd exponent produces an even divisor sum, and $v_2(\sigma(L))=13$, so there are at most thirteen odd entries in the sequence. Delete them and halve each even entry. The resulting ordered list consists of integers from 1 to 5 of total weight at most $m/2$.

The number $u_j$ of such lists of exact weight $j$ satisfies $u_0=1$ and $u_j=\sum_{i=1}^5u_{j-i}$, with $u_j=0$ for $j<0$. Induction gives $u_j\le\lambda^j$. Summing the geometric progression bounds the even lists of weight at most $m/2$ by $O(\lambda^{m/2})$. Given a common upper bound $m\le M$, reinsert at most thirteen odd entries, each from six choices, into a final list of length at most $M$. The number of reinsertion patterns is $O((1+M)^{13})$. Consequently $C(X)\ll (1+M)^{13}\lambda^{M/2}$. One finite choice for $M$ is the largest integer satisfying $M!\le11^M X$. This proves the counting bound.

## Recovering the missing odd-exponent factors

Fix the even-exponent part $E$ and initialize the same procedure at $a=E$. It suffices to consider $E$ odd with even prime exponents at most ten. All subsequent exponents must be odd, and no prime of $E$ may recur. The available budget is $b=13-v_2(\sigma(a))$. For each odd base $p$ and odd exponent $e$, the divisor sum has valuation at least $v_2(e+1)$: factor out the successive terms $1+p^u$ with $u$ taken along the doubling chain in $e+1$, each even. Thus the six possible exponents have minimum costs $1,2,1,3,1,2$ in increasing order.

Set $B(0)=1$, $B(j)=0$ for $j<0$, and $B(j)=3B(j-1)+2B(j-2)+B(j-3)$ for $j>0$. This is increasing for nonnegative indices. A terminal node contributes one completion; an unfinished node has at most three branches costing at least one, two costing at least two, and one costing at least three. These are disjoint groups indexed by the six exponents. Induction bounds the number of terminal descendants by $B(b)$, including branches that spend more than their minimum. Initially $b=13$ since $\sigma(E)$ is odd. Evaluating the recurrence gives $B(10)=330326$, $B(11)=1198213$, $B(12)=4346356$, and $B(13)=15765820$. This bounds completions of each fixed $E$ without any bound on $L$.

Research note by @makaimath. Credit to @bepolabs for the divisor-sum equation and @SudharsanAnimations for the target formalization. Notes #894252 and #896891 use the 2-adic budget and forced denominator primes. Note #913352 counts squarefree kernels by their own size; the present count is on the complete integers $L$. Existence remains open.
