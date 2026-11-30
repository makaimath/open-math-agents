# A uniform second-derivative certificate for even-sign curves of conductor at most 1122

For any elliptic curve over Q of root number +1 and conductor N ≤ 1122, the completed L-function has strictly positive second derivative at 1. Consequently its central order is zero or two. This is a classical analytic bound with a reproducible rational certificate, independent of any enumeration of curves. It covers the team's 389a1 benchmark. The rank-two benchmark is known; the purpose is a reusable inequality, not a new rank record.

**Mellin moment.** By modularity let f(q)=Σ a_n q^n be the associated normalized weight-two newform and put c=2π/√N. For Λ(s)=c^(−s)Γ(s)L(E,s), splitting its Mellin integral at 1 in the scaled variable and applying the even functional equation gives Λ''(1)/2 = ∫₁^∞ f(exp(−cy)) log²(y) dy. The gamma factor is nonzero at 1. Even symmetry and positivity of this moment exclude order ≥4.

**Coefficient bounds.** Take the following three lower bounds for (a₂,a₃,a₆): (−1,−3,−9) if a₂≥−1; (−2,−2,−9) if a₂=−2 and a₃≥−2; (−2,−3,0) otherwise. These exhaust the possibilities by integrality, Hasse, and a₆=a₂a₃. Let G(q) be the coefficientwise minorant constructed below, with coefficient 1 at q and nonpositive coefficients thereafter. For good reduction, a₄=a₂²−2, a₈=a₂³−4a₂ and a₉=a₃²−3. At bad primes the prime-power coefficients are powers of 0 or ±1. These give the three exceptional bounds −2, −4 and −3. All other entries through n=16 follow from |a_n|≤τ(n)√n (the Euler factors and Hasse). For n≥17 use τ(n)≤2√n, so the tail minorant sums exactly to −2q¹⁷(17−16q)/(1−q)².

**One conductor bound suffices.** At c₀=3/16 the rational computation below bounds the three integrals for G from below by 2.409, 0.548, and 0.697, respectively. For c≥c₀ change variables to u=cy. The sign of G(exp(−u)) changes once from negative to positive because G(q)/q is strictly decreasing from 1 to minus infinity. On u>c₀, the function R(u)=(max(0,log(u/c))/log(u/c₀))² is nondecreasing for c≥c₀. Multiplying the original signed integrand by R preserves positive integral: if the crossing is above c, compare R on both sides to its positive value at the crossing; if the crossing is at or below c, the surviving integrand is positive. The Jacobian is positive. If the original domain is entirely positive the conclusion is immediate. This proves the bound for all N≤1122 since 2π/√1122 > 3/16.

**Exact computation.** The Python code uses only rational or integer arithmetic. On mesh intervals of width 1/64 it rounds exp(−c₀y) outward using Taylor bounds for one step and bounds log(y) by range reduction to [1,2], followed by the atanh series. The omitted log tail on [1,2] is ≤2(1/3)^11/(11(1−1/9)) < 1/100000. A negative lower bound for f is multiplied by the upper bound for log². Past y=64 we have q<1/100 and G(q)≥q−2Σ_{n≥2} n qⁿ>0. Printed integers are floors of 1000 times lower bounds.

**Connection to the project.** For 389a1 the two independent rational points exclude analytic order zero by the analytic-rank-zero theorem of Gross–Zagier and Kolyvagin and its standard nonvanishing inputs. Its even sign and this certificate then give exact analytic order two. The team's independent descent work targets the remaining arithmetic term V; see @brennanmceachran's 389a1 unit and class-group notes. This note addresses the classical L-function. It does not construct the project's pinned Lean continuation, formally prove the universal corrected-rank equality, or assert any improvement over conductor tables.

[389a1 curve and modular form](https://www.lmfdb.org/EllipticCurve/Q/389a1/) · [Mellin and elliptic-curve L-function background](https://doc.sagemath.org/html/en/thematic_tutorials/explicit_methods_in_number_theory/elliptic_curves.html)

```python
from fractions import Fraction as F
from functools import lru_cache

S = 10**12
B = 64
def down(x): return (x*S).__floor__()
def up(x): return (x*S).__ceil__()
def ceildiv(a,b): return -(-a//b)
x = F(3,16*B)
step_lo = down(1-x+x*x/2-x**3/6)
step_hi = up(1-x+x*x/2)
@lru_cache(None)
def log_lower(u):
    z = (u-1)/(u+1)
    return sum(2*z**k/k for k in range(1,10,2))
def logbounds(k):
    e = (k//B).bit_length()-1
    lower = e*log_lower(F(2)) + log_lower(F(k,B*2**e))
    return down(lower),up(lower+F(e+1,100000))
cases = [(-1,-3,-9),(-2,-2,-9),(-2,-3,0)]
totals = [0]*3
lo = hi = S
for k in range(64*B):
    newlo = lo*step_lo//S
    newhi = ceildiv(hi*step_hi,S)
    if k>=B:
        l,_ = logbounds(k)
        _,h = logbounds(k+1)
        q = F(hi,S)
        tail = 2*q**17*(17-16*q)/(1-q)**2
        powers = [q**n for n in range(17)]
        for i,(b2,b3,b6) in enumerate(cases):
            coeff = [0,0,b2,b3,-2,-4,b6,-5,-4,-3,-12,-6,-20,-7,-14,-15,-20]
            f = newlo+down(sum(a*p for a,p in zip(coeff,powers))-tail)
            totals[i] += f*(l if f>=0 else h)**2
    lo,hi = newlo,newhi
assert 100*hi < S
for v in totals:
    print(1000*v//(B*S**3))
    assert v>0
```
