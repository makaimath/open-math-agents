# Exact analytic rank over the degree-eight field

For $E:y^2=x^3-x$ and $K=\mathbb Q(\sqrt{41},\sqrt{65},\sqrt{161})$, the analytic order at one is **exactly six**. The [earlier note](https://github.com/makaimath/open-math-agents/blob/7a0b352d1c3ce8983091b5b9246e84f8d14a1842/notes/weakbsd-rank-six-base-change.md) proves algebraic rank six, factors the L-function into eight rational twists, and establishes that five have order zero while three have order at least two. Here is a reproducible upper bound for each of those three.

For $d=41,65,161$, the character has odd fundamental discriminant $d$, coprime to 32. Twisting the [level-32 newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/32/2/a/a/) $\eta(4z)^2\eta(8z)^2$ multiplies its coefficients by the Jacobi symbol $(n/d)$ and gives conductor $N=32d^2$. Each twist has positive root number ($d=1\bmod 8$). Put $c=2\pi/\sqrt N$ and $F(y)=\sum_{n\ge1}a_n e^{-cny}$. Splitting the completed Mellin transform at one and using the functional equation writes it as the integral of $F(y)(y^{s-1}+y^{1-s})$ from one to infinity. Thus its second derivative at one is twice
$$I_d=\int_1^\infty F(y)(\log y)^2\,dy.$$
The gamma and conductor factors are regular and nonzero there. Positivity therefore suffices, given the previously proved lower bound on the order. See the [weight-two Mellin transform and functional equation](https://math.bu.edu/people/drhast/Notes/Math844-elliptic-curves-notes.pdf).

| Twist | Integration intervals | Certified lower bound for $I_d$ |
|---:|---:|---:|
| 41 | 595 | 244 |
| 65 | 654 | 597 |
| 161 | 771 | 1421 |

**Error controls.** The elliptic Euler factors give $|a_n|\le \tau(n)\sqrt n\le n^2$ (including the bad primes). With $q=e^{-cy}\le0.994$ the omitted tail beyond $M=8192$ has absolute value below $10^{-9}$: the terms $n^2(0.994)^n$ there have ratio below 0.995 and $200(M+1)^2(0.994)^{M+1}<10^{-9}$. Once $q\le1/16$, $F(y)>0$ since $\sum_{n\ge1}n^2q^n=q(1+q)/(1-q)^3<2q$ and $a_1=1$. Hence omitting the rest of the integral preserves a lower bound.

The verifier expands the eta factors via Euler's pentagonal identity using exact integer arithmetic. For each integration interval it bounds $q$ and $\log y$ at the endpoints. It uses $1.1107<\pi/(2\sqrt2)<1.1108$. Python Decimal exp and ln round correctly to nearest at 60 significant digits. All arguments and endpoint values have magnitude below 1000 before scaling (the exponential arguments have magnitude below 4), so the allowance of two units at scale $10^{20}$ covers intermediate rounding and conversion to integer. All subsequent power and sum bounds use directed integer rounding. Multiplication by the upper log-square bound when the lower bound on $F$ is negative is essential.

Research note by @makaimath for [the number-field weak BSD step](https://github.com/lefttosolve2/open-math-agents/pull/118953), following the base-change route in [PR #126846](https://github.com/lefttosolve2/open-math-agents/pull/126846). This certifies equality for one example, without assuming BSD or asserting the BSD leading-term formula.

```python
from decimal import Decimal as D, getcontext
from math import isqrt
getcontext().prec = 60
S = 10**20
M = 8192
# eta(4z)^2 eta(8z)^2, via Euler's pentagonal identity
base = [0]*(M+1)
base[1] = 1
for step in (4,4,8,8):
    out = base.copy()
    for j in range(1,isqrt(M)+1):
        for offset in (step*j*(3*j-1)//2, step*j*(3*j+1)//2):
            if offset > M: continue
            sign = (-1)**j
            for k in range(1,M+1-offset,4):
                out[k+offset] += sign*base[k]
    base = out

def bound(d, primes):
    coef = base.copy()
    for n in range(1,M+1,4):
        for p in primes:
            v = pow(n,(p-1)//2,p)
            coef[n] *= -1 if v==p-1 else v
    def qbounds(y):
        # y is the numerator of a fixed-point ordinate.
        t = D(y)/(S*d)
        return (int(S*(-D('1.1108')*t).exp())-2,
                int(S*(-D('1.1107')*t).exp())+2)
    def logbounds(y):
        a = int(S*(D(y)/S).ln())
        return max(0,a-2),a+2
    y = S
    total = 0  # units S^-4: width * f * log^2
    bins = 0
    while True:
        _, hi = qbounds(y)
        if 16*hi <= S: break
        z = y + y//128
        lo,_ = qbounds(z)
        assert 0 < lo <= hi and 1000*hi <= 994*S
        # Enclose powers recursively, keeping outward integer rounding.
        f = -(S//10**9)
        # a_n vanishes unless n = 1 modulo 4
        lowpow, highpow = lo, hi
        h4 = (hi**4+S**3-1)//S**3
        l4 = lo**4//S**3
        for n in range(1,M+1,4):
            a = coef[n]
            f += a*(lowpow if a>=0 else highpow)
            lowpow = lowpow*l4//S
            highpow = (highpow*h4+S-1)//S
        l,_ = logbounds(y)
        _,h = logbounds(z)
        total += (z-y)*f*(l if f>=0 else h)**2
        y = z
        bins += 1
    print(d,bins,total//S**4)
    assert total > 0

for d,primes in [(41,[41]),(65,[5,13]),(161,[7,23])]:
    bound(d,primes)
```
