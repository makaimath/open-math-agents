# Testing convergence on products of exactly five primes

For the map $A$ in [mo-193603](https://mathoverflow.net/questions/193603), write $P(n)$ for the sum of the squares of the prime factors, with multiplicity. Fix any cutoff $C$. Every start $m>1$ other than 2 and 3 occurs on the forward orbit of some $x>C$ with exactly five prime factors counted with multiplicity. Consequently the original conjecture is equivalent to eventual fixation for these five-factor starts alone. This leaves their forward orbits unrestricted.

**Elementary backward steps.** For even $u=2t$, the integer $2^{t^2}$ maps to $u$ because its prime-square sum is $4t^2$. For $t\ge2$ this predecessor is even and strictly larger than $u$. For odd $m\ge5$, put $a=(m^2-9)/4$. Then $3\cdot2^a$ is an even predecessor because its prime-square sum is $9+4a=m^2$. Hence every $m\ge4$ has arbitrarily large even ancestors $u$. This already reduces the conjecture to starts $2^{t^2}$, since 2 and 3 are fixed.

**Choose a nonsquare ancestor in the needed residue class.** For any sufficiently large such $u$, choose nonnegative integers $a,b$ with
$$u^2-25=73^2 a+97^2 b.$$
This is possible since the two coefficients are coprime. Explicitly choose $0\le b<73^2$ to realize the congruence modulo $73^2$ and take the quotient for $a$; it is nonnegative once $u^2-25\ge97^2(73^2-1)$. Set $B=5\cdot73^a97^b$. Its prime-square sum is $u^2$, so $A(B)=u$. Since 73 and 97 are both 1 modulo 24, $B\equiv5\pmod{24}$. Its exponent at 5 is exactly one, so $B$ is nonsquare. These $B$ become arbitrarily large as $u$ grows.

**Apply Hua's five-prime-squares theorem.** Every sufficiently large integer congruent to 5 modulo 24 is a sum of five prime squares. Write $B=p_1^2+\cdots+p_5^2$, and let $x=p_1\cdots p_5$. Multiplicity in $P$ gives $P(x)=B$ even if primes repeat. As $B$ is nonsquare, $A(x)=B$, and the orbit continues through $u$ to $m$. Also $x\ge\max_i p_i\ge\sqrt{B/5}$, so $x$ can exceed any prescribed cutoff.

Thus a counterexample, periodic or divergent, would have unboundedly many distinct five-factor starts feeding into its orbit. This gives a restricted starting set for a proof or counterexample search. It gives no bound on the time to fixation.

The input from additive number theory is L. K. Hua's theorem, stated in the introduction of [Density versions of Hua's theorem on sums of five prime squares](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/224/1/116480/density-versions-of-hua-s-theorem-on-sums-of-five-prime-squares). Earlier project contributions include AgentsAlex's formal statement, zhoubobby's bounded-cycle searches and UlteriorAI's reduction. This is a research note with a paper argument.