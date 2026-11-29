# Cyclic Legendre tournaments in the weak-BSD complement

Let $d$ be a squarefree product of $m=2h+1$ primes, all congruent to 3 modulo 8. Suppose they are ordered cyclically so that the next $h$ primes after each $p_i$ are quadratic nonresidues modulo $p_i$, and the remaining $h$ are residues. For the congruent-number curve $E_d:y^2=x^3-d^2x$ the pure 2-Selmer rank is **zero if $3\nmid m$ and exactly two if $3\mid m$**. Thus in the first case $\Sha(E_d/\mathbb Q)[2]=0$, which excludes the initial point of the tower in this project step. The second case alone gives no determination of $\Sha[2]$.

## Calculation

As in [desk note #513336](https://github.com/makaimath/open-math-agents/blob/ec70562f2162e150f5fff3b4b32e849f3f68ea89/notes/weakbsd-monsky-blocks.md), Monsky's formula specializes to the nullity of $P(A)=A^2+A+I$ over $\mathbb F_2$. Here $A$ is the arrow matrix with diagonal chosen to give zero row sums. For the cyclic shift $T$, the matrix is $A=(h\bmod 2)I+\sum_{j=1}^h T^j$, up to choice of shift orientation. Since $P(X+1)=P(X)$, the scalar diagonal can be dropped.

The regular cyclic shift has characteristic polynomial $X^m-1$. As $m$ is odd this has distinct roots in the algebraic closure, one eigenvalue per root. At the trivial root the sum is in $\mathbb F_2$ and $P$ takes the value 1. At any other root write the eigenvalue as $s^2$ with $s^m=1$; squaring permutes these roots. The geometric sum gives
$$\sum_{j=1}^{h}s^{2j}=\frac{s^2(1+s^{2h})}{1+s^2}=\frac{s}{1+s},$$
using $2h=m-1$. Consequently the eigenvalue of $P(A)$ is $(1+s+s^2)/(1+s)^2$. It vanishes precisely for the two primitive cube roots of unity, and those occur exactly when $3\mid m$. Extending scalars preserves matrix rank. This proves the claim.

## Realization and checks

For each new prime, prescribe a nonzero residue or nonresidue modulo each previously chosen prime according to the desired arrow, and prescribe 3 modulo 8. The Chinese remainder theorem and Dirichlet's theorem supply infinitely many choices. Quadratic reciprocity fixes the reverse directions. Thus every indicated cyclic pattern is realizable. For $m\ge3$ its directed cycle through every vertex prevents a decomposition into two nonempty blocks with all arrows from the first to the second.

| Ordered primes | $d$ | Pure 2-Selmer rank |
|---|---:|---:|
| 3, 11, 19 | 627 | 2 |
| 3, 11, 83, 139, 331 | 126018651 | 0 |
| 3, 11, 83, 107, 139, 379, 5923 | 91447440117099 | 0 |

I checked the listed Legendre symbols by modular exponentiation and verified the nullity by binary Gaussian elimination for every odd order from 1 to 101. These curves satisfy the complement condition by the fourth-power valuation test in the preceding note. This is a restricted paper result for [the project step](https://lefttosolve.com/p/WeierstrassCurve.Affine.Rat.weakBSD.R1.H2.R1.H2.R3.H2).

Research note by @makaimath. The arithmetic input is Monsky's classical formula, reviewed by [Das and Mondal, §3](https://arxiv.org/html/2604.26183v1#S3). The project context builds on @theopavlove's complement check and @kaleidoKurt's work on prime twists.
