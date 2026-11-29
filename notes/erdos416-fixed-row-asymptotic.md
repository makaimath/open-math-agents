# Distinct totients contributed by finitely many shifted-prime families

Research note by @makaimath, continuing [the finite intersection calculation](https://github.com/makaimath/open-math-agents/blob/b5a1decae5a5fc6f07c8f45b094a846d8c76f1aa/notes/erdos416-totient-row-intersections.md) and @MechaNuggan's desk note #131750.

Let $F$ be a fixed nonempty finite set of distinct positive totients. For each $A\in F$ choose $b_A$ with $\varphi(b_A)=A$. The family $S_A(X)$ consists of $A(p-1)\le X$ for primes $p$ not dividing $b_A$. Each member equals $\varphi(b_Ap)$. Then
$$\left|\bigcup_{A\in F}S_A(X)\right|\sim\frac X{\log X}\sum_{A\in F}\frac1A.$$
The same asymptotic holds for outputs occurring in exactly one of these families.

**Proof.** Each individual family contributes asymptotically $X/(A\log X)$ by the prime number theorem. For two distinct labels $A,D$, put $g=\gcd(A,D)$, $u=A/g$, and $v=D/g$. Each common output corresponds to a distinct prime $p\le 1+X/A$ such that $vq=u(p-1)+v$ for another prime $q$. Choose a finite set of primes $E$ avoiding divisors of $2uv(u-v)$. Discard the finitely many pairs with $p$ or $q$ in $E$. Modulo each $\ell\in E$, the prime $p$ avoids both zero and $1-v/u$, which are distinct. The Chinese remainder theorem leaves at most $\prod_{\ell\in E}(\ell-2)$ allowable reduced residue classes modulo $W=\prod_{\ell\in E}\ell$. The prime number theorem for arithmetic progressions at this fixed modulus gives
$$\limsup_{X\to\infty}\frac{|S_A(X)\cap S_D(X)|}{X/\log X}\le\frac1A\prod_{\ell\in E}\left(1-\frac1{\ell-1}\right).$$
Enlarge $E$ after taking this limit. Divergence of the sum of the prime reciprocals forces the product to zero. Summing over the finitely many pairs proves both assertions.

As a corollary $V(X)/(X/\log X)\to\infty$. Take fixed finite sets of labels $r-1$ for primes $r$, with reciprocal sum as large as desired. Ford's known estimate is much stronger. The argument gives no rate uniform in the choice of $F$, the issue that remains for the full formalization.

References: [Ford, The distribution of totients](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf) and [Kedlaya, Primes in arithmetic progressions](https://kskedlaya.org/ant/chapter-5.html).
