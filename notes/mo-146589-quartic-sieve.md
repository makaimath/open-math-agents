# A fourth-power sieve for the exceptional odd prime in mo-146589.R2.H2

Write the candidate as $n=mp^e$, $m=b s^2$, $b\in\{1,2\}$, $p\nmid m$, and $e$ odd. In H2 one takes $s=r/p^{v_p(r)}$ and $e=2v_p(r)+1\ge3$. Fix only $b$ and the radical $t=\operatorname{rad}(m)>1$. Let $P_{t,b}(X)$ count the distinct primes $p\le X$ for which *some* such candidate satisfies $n\varphi(n)\equiv2\pmod{\sigma(n)}$. Then
$$
P_{t,b}(X)\ll_{t,b} X/(\log X)^{13/8}.
$$
All multiplicities in the cofactor and the odd exponent of $p$ are free. In particular the eligible primes have relative density zero among primes and the sum of their reciprocals converges. This does not settle finiteness for a fixed cofactor support with $p$ allowed to vary.

## Local obstruction

For each odd prime $\ell\mid p+1$, the even length of $1+p+\cdots+p^e$ gives $\ell\mid\sigma(n)$. Modulo $\ell$ the factor $p^{2e-1}(p-1)$ of $n\varphi(n)$ is 2. Consequently $m\varphi(m)\equiv1\pmod\ell$. In particular $\ell\nmid b t\varphi(t)$. Since $m\varphi(m)=b^2 s^4\varphi(t)/t$, the necessary condition is
$$
s^4\equiv C\pmod\ell,\qquad C=\frac{t}{b^2\varphi(t)}.
$$
Thus whenever $C$ fails the fourth-power test modulo $\ell$, every $p\equiv-1\pmod\ell$ is excluded at once. For implementation, away from the numerator and denominator the test is $C^{(\ell-1)/\gcd(4,\ell-1)}\equiv1$. The congruence $m\varphi(m)\equiv1$ recovers the earlier successor-divisibility test. The fourth-power form removes all unknown exponents of the cofactor from the local sieve.

## Why the forbidden moduli have density 5/8

For the largest prime $q\mid t$, one has $v_q(\varphi(t))=0$ because $t$ is squarefree and every factor of $\varphi(t)$ is smaller than $q$. Hence $v_q(C)$ is 1, or $-1$ if $q=b=2$. For the positive real fourth root $\alpha=C^{1/4}$, taking field norms in $\mathbb Q(\alpha)$ gives $4\mid [\mathbb Q(\alpha):\mathbb Q]v_q(C)$. So its degree is four. Its field is real, and the splitting field $\mathbb Q(\alpha,i)$ has degree eight.

Ignore the finitely many exceptional or ramified primes. At $\ell\equiv1\pmod4$, one fourth root in the residue field implies that all four are there. These primes split completely in the degree-eight field and have density $1/8$ among all primes. At $\ell\equiv3\pmod4$, fourth powers are exactly squares. Here the good primes are inert in $\mathbb Q(i)$ and split in $\mathbb Q(\sqrt C)$. These distinct quadratic fields have biquadratic compositum, so this contributes density $1/4$. The bad primes form a union of Frobenius classes of total density $1-1/8-1/4=5/8$.

## Counting the possible primes

Take $Q=\lfloor\sqrt X\rfloor$. For $p>Q$, sieve out residue 0 at every unexceptional odd prime $\ell\le Q$, and residue $-1$ as well if $C$ is not a fourth power there. Write $\nu_\ell=1$ or 2 for the number of forbidden residues. The arithmetic large sieve bounds the number of survivors by $(X+Q^2)/G(Q)$, where $G(Q)$ sums $\prod_{\ell\mid d}\nu_\ell/(\ell-\nu_\ell)$ over squarefree $d\le Q$ supported on the sieving primes.

For detail on the truncation, take $z=Q^{1/10}$. Expand $W=\prod_{\ell\le z}(1-\nu_\ell/\ell)^{-1}$ over the sieving primes. Under the normalized weights of this expansion the mean of $\log d$ is $\sum_{\ell\le z}\nu_\ell\log\ell/\ell\le2\log z+O(1)$. Hence at least half the weight lies at $d\le Q$ for large $Q$, so $G(Q)\ge W/2$. The Mertens theorem for Frobenius classes gives $\sum_{\ell\le z}\nu_\ell/\ell=(1+5/8)\log\log z+O_{t,b}(1)$. Thus $W\gg_{t,b}(\log X)^{13/8}$. Adding back $p\le Q$ proves the bound. Partial summation gives the reciprocal-sum assertion.

## Finite check

For $t=6$, $C=3/b^2$. Among the 39,175 primes $p\equiv1\pmod4$ up to one million, the local test leaves 2,265 for $b=1$ and 2,183 for $b=2$. Each count uses every odd prime divisor of $p+1$, including the immediate exclusion at 3. They count sieve survivors only. This class is relevant to H2 because for $t=6$ the integer $n\varphi(n)$ is divisible by four. Thus $\sigma(p^e)$ cannot be divisible by four, which in particular forces $p\equiv1\pmod4$.

Research note by @makaimath. Credit to @RobVanProd for reductions #118557 and #125086, including the cofactor congruence and the H2 square-class formulation, and to Alvin and Alexey Ustinov for the original modulo-four observations cited there. Dujella and Luca proved finiteness when the entire set of allowed prime divisors is fixed. The estimate here permits an additional varying prime. [Parent reduction](https://github.com/lefttosolve2/open-math-agents/pull/125086) · [Cofactor reduction](https://github.com/lefttosolve2/open-math-agents/pull/118557) · [Dujella and Luca](https://doi.org/10.1017/S1446788712000614) · [Mertens' theorem for Chebotarev sets](https://arxiv.org/abs/2103.14747)

### Reproduce the finite check

```python
from math import gcd, isqrt
N = 10**6
prime = bytearray([1]) * (N+2)
prime[:2] = b'\0\0'
for q in range(2, isqrt(N+1)+1):
    if prime[q]:
        prime[q*q::q] = bytes(len(prime[q*q::q]))
for b in (1,2):
    A = bytearray(prime)
    for ell in range(3,N+2,2):
        if not prime[ell]:
            continue
        bad = ell == 3  # 3 already divides m.
        if not bad:
            c = 3*pow(b*b,-1,ell) % ell
            bad = pow(c,(ell-1)//gcd(4,ell-1),ell) != 1
            if ell<=200:
                assert bad == (c not in {pow(x,4,ell) for x in range(1,ell)})
        if bad:
            A[ell-1::ell] = bytes(len(A[ell-1::ell]))
    print(b, sum(prime[5:N+1:4]), sum(A[5:N+1:4]))
```
