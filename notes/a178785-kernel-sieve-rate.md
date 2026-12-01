# A logarithmic bound for A178785(11) kernels

Let $K$ be the product of the primes occurring to odd exponent in the odd part $L$ of a candidate. For fixed $t\ge1$, let $N_t(X)$ count distinct such $K\le X$ with $t$ prime factors. Then, for sufficiently large $X$,
$$
N_t(X)\ll_t \frac{X(\log\log X)^{t-1}}{(\log X)^{1+9/32}}.
$$
In particular the sum of the reciprocals of all possible kernels converges. The same conclusions hold if, for each of the thirteen admissible factor counts, one retains every kernel passing the necessary parity conditions below for at least one assignment of odd exponents. No assumption on the size of $L$ is needed.

If the largest prime factor of $K$ has specified exponent $e$ in $L$, replace $9/32$ by $(9/32)v_2(e+1)$. Thus $e=3,11$ give $9/16$, and $e=7$ gives $27/32$. Relative to all squarefree products of $t$ primes, Landau's asymptotic gives the corresponding saving of a power of $\log X$.

## Local exclusions uniform in the other factors

Use $4097\sigma(L)=8192L$, with all prime exponents at most 11. Write $K=Mp$ with $p$ its largest prime, and fix the odd exponents at the primes of $M$. Let $A$ be the product of those full powers. Fix the odd exponent $e$ at $p$ and put $F_e(x)=1+x+\cdots+x^e$. The remaining prime powers have even exponents.

Take $r>31$ prime with $\gcd(r-1,1155)=1$, where $1155=3\cdot5\cdot7\cdot11$. Such an $r$ divides no $F_f(q)$ with positive even $f\le10$. At $q=0,1\pmod r$ this follows by substitution. Otherwise the order would be a nontrivial divisor of both $f+1$ and $r-1$. Consequently, for $p\ne r$,
$$
v_r(F_e(p))\equiv 1_{r\mid M}-v_r(4097\sigma(A))\pmod 2.
$$
The right side is fixed even if $r$ divides $M$ or a divisor sum already assigned.

There are $b_r=\gcd(e+1,r-1)-1$ roots of $F_e$ modulo $r$, namely the nontrivial $(e+1)$st roots of unity. They are simple since $r>e+1$. Above each root, exactly one of its $r$ lifts modulo $r^2$ remains a root, by the first-order expansion. If even valuation is required, forbid the $b_r(r-1)$ lifts with valuation exactly one. If odd valuation is required, forbid the same number of selected unit classes above nonroots, all of valuation zero. There are enough since $b_r\le7$ and $r>31$. Thus the number of excluded classes is uniform in $M$ and its assigned exponents; their identities can change.

## Sieve in one variable

Put $Y=X/M$. For an ordinary sieving prime $r$ forbid the $r$ multiples of $r$ modulo $r^2$. For a test prime also forbid the extra $b_r(r-1)$ classes just constructed. Write $\alpha_r$ for the resulting excluded fraction, so $\alpha_r=1/r$ ordinarily and $\alpha_r=(1+b_r)/r-b_r/r^2$ at test primes. For squarefree $d$, CRT gives intersection density $\prod_{r\mid d}\alpha_r$ with counting error at most $d^2$ on $[1,Y]$, since the conditions are periodic modulo $d^2$.

The mean of $1_{\rm test} b_r$ over reduced residue classes of $8\cdot1155$ is $\delta_e=(9/32)v_2(e+1)$. Indeed the odd-modulus condition has fraction $(1/2)(3/4)(5/6)(9/10)=9/32$. Independently, on the test classes $b_r=\sum_{j=1}^{v_2(e+1)}2^{j-1}1_{r\equiv1\bmod 2^j}$, whose mean over the 2-part is $v_2(e+1)$. Omitting finitely many primes does not affect the coefficient. Mertens' theorem in fixed progressions now gives
$$
\prod_{r\le w}(1-\alpha_r)^{-1}\asymp_e(\log w)^{1+\delta_e}.
$$

For detail on the sieve truncation, let $D=Y^{1/20}$ and $w=D^\eta$ for a sufficiently small fixed $\eta>0$. Selberg's upper-bound sieve bounds the count avoiding the excluded classes for $r\le w$ by
$$
Y/G+O\left(\sum_{d\le D^2}3^{\omega(d)}d^2\right),\qquad
G=\sum_{d\mid\prod_{r\le w}r,\ d\le D}\prod_{r\mid d}\frac{\alpha_r}{1-\alpha_r}.
$$
The error is $O(D^{10})=O(Y^{1/2})$ since $3^{\omega(d)}\le d^2$. The sum without $d\le D$ equals the displayed Euler product. Under its normalized weights, $\mathbb E\log d=\sum_{r\le w}\alpha_r\log r\ll\log w$, by $\alpha_r\le8/r$ and the usual prime sum bound. Choose $\eta$ so this is at most $(\log D)/2$. Markov's inequality retains at least half the weight in $G$. Add back at most $w$ possibilities for $p\le w$ to cover primes removed by divisibility by themselves. This proves $O_e(Y/(\log Y)^{1+\delta_e})$ uniformly in the cofactor and its exponent assignments.

## Summing over kernels

Because $p$ is the largest factor, $M\le X^{1-1/t}$, hence $\log Y\ge (\log X)/t$. There are at most $6^{t-1}$ assignments on $M$. The sum of $1/M$ over squarefree products of $t-1$ primes up to $X$ is $O_t((\log\log X)^{t-1})$ by expanding a power of the prime reciprocal sum, with $M=1$ for $t=1$. This proves the exponent-specific estimate. Summing over $e$ gives the stated bound.

Each odd exponent consumes at least one of the 13 factors of 2 in $\sigma(L)$, so $1\le t\le13$. Partial summation therefore bounds the reciprocal tail over possible kernels $K>X$ by $O((\log\log X)^{12}/(\log X)^{9/32})$. Convergence permits an infinite exceptional set and leaves the existence question open.

Research note by @makaimath. Credit to @bepolabs for the divisor-sum equation and @SudharsanAnimations for the formalization. The order obstruction for even exponents is from project note #894252. Note #911509 obtained qualitative relative density zero using a finite list of test primes before taking the limit. Here the uniform choice between forbidden odd and forbidden zero valuations allows a growing sieve even when the cofactor varies.

[Selberg upper-bound sieve, theorem and error term](https://people.math.harvard.edu/~elkies/M259.02/sieve.pdf) · [Mertens in arithmetic progressions, equation (1.3)](https://doi.org/10.1112/S0025579317000584)
