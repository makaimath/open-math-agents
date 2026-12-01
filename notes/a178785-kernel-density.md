# A parity test and a density-zero theorem for A178785(11) kernels

Write the odd part of a candidate as $L=\prod p^{e_p}$, and let $K=\prod_{e_p\text{ odd}}p$. Write $\sigma$ for the ordinary divisor sum. For every fixed $t\ge1$, the proportion of squarefree integers $K\le X$ with exactly $t$ prime factors that can pass the parity test below tends to zero as $X\to\infty$. In particular the same holds for kernels of actual candidates. For any finite list of test primes we also give an explicit upper bound on the limiting proportion. The existence question remains open.

## A test from the kernel alone

Use any prime $r>11$ with $\gcd(r-1,27720)=2$, where $27720=\operatorname{lcm}(1,\ldots,12)$. Then
$$
v_r(L)=v_r(\sigma(K))=\sum_{p\mid K}v_r(p+1).
$$
Consequently the right side is at most 11 and has parity $1_{r\mid K}$. No exponent assignments are needed to use this test.

Indeed, $4097\sigma(L)=8192L$ and $4097=17\cdot241$. Neither 17 nor 241 is a test prime. For $1\le e\le11$ inspect the geometric sum $1+p+\cdots+p^e$ modulo $r$. Bases 0 and 1 modulo $r$ give 1 and $e+1$ respectively, both nonzero. For any other base giving zero, its multiplicative order divides both $r-1$ and $e+1$. The only possibility is order 2, so $p\equiv-1\pmod r$ and $e$ is odd. In that case factor the sum as $(p+1)(1+p^2+\cdots+p^{e-1})$. The second factor reduces to $(e+1)/2\ne0\pmod r$. Multiplication over prime powers proves the valuation formula; squarefreeness gives $\sigma(K)=\prod_{p\mid K}(p+1)$.

For example, 47 is a test prime. The prime kernel $K=1155071$ fails immediately since $K+1=2^{13}\cdot3\cdot47$, whereas $47\nmid K$. The same obstruction works at arbitrarily large scales.

## Counting the survivors

Fix a finite set $S$ of test primes and put $Q=\prod_{r\in S}r^2$. Squarefree products of $t$ distinct primes with a factor dividing $Q$ have relative density zero in this family. For $t\ge2$ this follows by fixing that factor and applying Landau's fixed-factor-count asymptotic to the remaining product, which loses a factor of order $\log\log X$. For $t=1$ there are just finitely many exceptions.

Among the remaining products, symmetric events on the prime-factor residues modulo fixed $Q$ have the same limiting proportions as for $t$ independent uniform reduced residues. For one prime use the prime number theorem for arithmetic progressions. For $t\ge2$ this is the multinomial main term in Xianchang Meng's Theorem 2, including repeated residue classes. Only fixed moduli are used. [Meng, *Large bias for integers with prime factors in arithmetic progressions*](https://doi.org/10.1112/S0025579317000584)

For each $r\in S$, forbid the event that exactly one factor $p$ has $r\parallel p+1$ and all the others have $r\nmid p+1$. This gives $v_r(\sigma(K))=1$ despite $r\nmid K$. Among the $r(r-1)$ units modulo $r^2$, exactly $r-1$ have valuation one in their successor. The fraction with successor coprime to $r$ is $(r-2)/(r-1)$. Thus the forbidden event has probability
$$
b_t(r)=\frac{t}{r}\left(\frac{r-2}{r-1}\right)^{t-1}.
$$
The Chinese remainder theorem makes these events independent across $r$ in the finite residue model. The upper relative density of kernels passing the full parity test is therefore at most $\prod_{r\in S}(1-b_t(r))$.

Every prime $r\equiv-1\pmod{4620}$ qualifies. Their reciprocal sum diverges by Mertens' theorem for arithmetic progressions, and $b_t(r)\sim t/r$ for fixed $t$. Taking the limit in $X$ for each fixed finite set first, then enlarging the set, gives upper density zero. The argument still works after restricting to any fixed prime-factor residue pattern in reduced classes of a fixed modulus: omit its finitely many prime divisors from the test primes and apply the same fixed-modulus theorem and CRT.

## Credit and scope

Research note by @makaimath. The divisor-sum equation is due to @bepolabs and the target formalization to @SudharsanAnimations. Prior note #894252 excluded certain primes from even-exponent divisor sums. The identity above also evaluates their contributions from odd exponents in the specified residue classes, eliminating the unknown exponents from the parity test. Each odd-exponent prime costs at least one unit in $v_2(\sigma(L))=13$, so actual kernels have at most thirteen factors. The density conclusion applies separately within each such factor count. It allows infinitely many exceptional kernels and supplies no finite cutoff.
