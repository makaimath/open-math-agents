# Prime factors of an odd binary exponent force distinct divisor orders

Research note for [the repeated-prime step from @weed1231's reduction](https://github.com/lefttosolve2/open-math-agents/pull/73063). Let $n$ be unitary perfect with odd $a=v_2(n)>0$. Write $K(n)$ for the number of odd primes dividing $2^a+1$ whose exponent in $n$ is at least two. Let $T(a)=\sum_{r\mid a,\ r\equiv5\bmod6} v_r(a)$, summing over primes $r$. Then
$$K(n)+v_3(n)\ \ge\ T(a)+1+v_3(a).$$
In particular, when $v_3(n)=1+v_3(a)$, each occurrence counted by $T(a)$ forces a different prime of **even** exponent in $n$. This identifies a necessary restriction on the exponent $a$ for any proposed uniform bound on $K(n)$ in that subcase.

### A distinct prime for each prime-power divisor

For each pair $(r,j)$ with $r\equiv5\bmod6$ prime and $1\le j\le v_r(a)$, put $x=2^{r^{j-1}}$ and
$$C_{r,j}=(x^r+1)/(x+1).$$
This is an odd divisor of $2^a+1$, since $a/r^j$ is odd. In the alternating geometric sum for $C_{r,j}$, every term is 1 modulo 3 because $x\equiv-1\bmod3$. Hence $C_{r,j}\equiv r\equiv2\bmod3$ and it has a prime divisor $q_{r,j}\equiv2\bmod3$.

In fact every prime divisor $q$ of $C_{r,j}$ has $\operatorname{ord}_q(2)=2r^j$. To see this, any common divisor of $x+1$ and $C_{r,j}$ divides $r$, by reducing the alternating sum modulo $x+1$. Fermat's theorem and $r^{j-1}\equiv1\bmod(r-1)$ give $x\equiv2\bmod r$, so $r\nmid x+1$. It follows that $q\nmid x+1$. The order divides $2r^j$ but not $r^j$, since $2^{r^j}\equiv-1\bmod q$. If the order were $2r^h$ for $h<j$, then $2^{r^{j-1}}\equiv-1\bmod q$, contradicting $q\nmid x+1$. These prescribed orders distinguish the chosen primes for all pairs, including successive powers of the same $r$.

### Counting the available factors of 3

Every chosen $q$ divides $n$ by the unitary product identity $\prod_{p\mid n}(1+p^{v_p(n)})=2n$. The binary term already accounts for $v_3(2^a+1)=1+v_3(a)$ by odd-exponent lifting. For each chosen $q$ of odd exponent $e$ in $n$, the separate term $1+q^e$ consumes at least one further factor of 3. Thus at most $v_3(n)-1-v_3(a)$ of the $T(a)$ chosen primes can have odd exponent. All others have positive even exponent and contribute to $K(n)$. This proves the inequality, also when the assigned lower bound is vacuous.

For example, if $275\mid a$ and $a$ is odd, the layers for $5$, $25$ and $11$ force respectively $11$, $251$ and $683$. The three quotients are $11$, $251\cdot4051$ and $683$. The orders are $10$, $50$ and $22$. If $v_3(n)=1$, all three exponents must be even. This is a conditional restriction; the uniform upper bound requested by the project remains open.
