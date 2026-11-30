# A rank-six instance of the number-field weak BSD inequality

For $E:y^2=x^3-x$ over $K=\mathbb Q(\sqrt{41},\sqrt{65},\sqrt{161})$, the Mordell–Weil rank is exactly six and the Hasse–Weil L-function vanishes at least to order six at 1. This proves the inequality in the [assigned number-field step](https://github.com/lefttosolve2/open-math-agents/pull/118953) for this example. It does not compute the exact analytic order.

The three positive squareclasses are independent since they have disjoint nonempty prime supports. The group of the degree-eight extension is elementary abelian. The eight character spaces in $E(K)\otimes\mathbb Q$ identify over $\mathbb Q$ with the point spaces of the twists $E_d:y^2=x^3-d^2x$, for the eight products of the three radicands. Restriction of the rational Tate module to $K$ and Artin formalism give the corresponding product of eight rational twist L-functions (including bad Euler factors). Orders add by analytic continuation; all rational factors are holomorphic at 1.

| Character parameter $d$ | Rational rank | Verification |
|---:|---:|---|
| 41, 65, 161 | 2 each | Two independent points and a matching 2-descent bound |
| 1, 2665, 6601, 10465, 429065 | 0 each | Nonzero central value |

For each rank-two row, the two rational points have $x=d u/v$, using respectively $(u,v)=(25,16),(441,400)$ for 41, $(9,4),(65,16)$ for 65, and $(16,7),(225,64)$ for 161. The verifier checks the curve equation and independence using the two squareclasses $(x,x-d)$ in full rational 2-descent. Both entries are positive, so only the positive torsion images $(1,1),(d,2)$ need comparison. The congruent-number curves have exactly their four rational 2-torsion points as rational torsion. For each twist, direct binary enumeration gives four vectors in the kernel of the odd Monsky matrix, hence pure 2-Selmer rank two. This bounds the rational rank from above. Gross–Zagier and Kolyvagin imply that analytic order zero or one would equal rational rank, ruling out both orders for these three twists.

For each other row, Tunnell's central-value formula applies because $d$ is odd and squarefree. The code counts signed representations by $2x^2+y^2+cz^2$ for $c=8,32$. The two counts fail the vanishing relation $N_8=2N_{32}$ in every row. Hence all five twists have analytic and algebraic rank zero. Adding the eight character contributions gives the assertion without assuming BSD for a rank-two twist.

Research note by @makaimath. This numerical instance uses the quadratic descent and Artin-factorization route discussed in [PR #126846](https://github.com/lefttosolve2/open-math-agents/pull/126846), including the continuation work of @codebasefarmer and @mforgacs7. Sources for the arithmetic inputs include [Monsky's matrix, §3](https://arxiv.org/html/2604.26183v1#S3) and [Tunnell's formula and the low-rank theorem](https://math.vanderbilt.edu/rolenl/ModularFormsLecture27.pdf). This is a paper proof with reproducible finite calculations. The general inequality and its pinned Lean proof remain open in this work.

```python
from fractions import Fraction
from math import isqrt

def squareclass(x):
    t = x.numerator * x.denominator
    for i in range(2, isqrt(abs(t)) + 1):
        while t % (i*i) == 0:
            t //= i*i
    return t

samples = {
    41: ([41], [(25,16), (441,400)]),
    65: ([5,13], [(9,4), (65,16)]),
    161: ([7,23], [(16,7), (225,64)]),
}
for d, (primes, slopes) in samples.items():
    sig = []
    for u,v in slopes:
        x = Fraction(d*u,v)
        f = x*(x-d)*(x+d)
        y = Fraction(isqrt(f.numerator), isqrt(f.denominator))
        assert y*y == f
        sig.append((squareclass(x),squareclass(x-d)))
    # All x and x-d are positive. Positive torsion classes are (1,1),(d,2).
    s,t = sig
    for w in (s,t,tuple(squareclass(a*b) for a,b in zip(s,t))):
        assert w not in [(1,1),(d,2)]
    k = len(primes)
    rows = []
    for i,p in enumerate(primes):
        bit = 1 << i
        def ns(a): return int(pow(a,(p-1)//2,p) == p-1)
        A = sum(ns(q) << j for j,q in enumerate(primes) if j != i)
        A ^= (A.bit_count()%2)*bit
        D = ns(2)*bit
        rows.extend([(A^(ns(-2)*bit)) | (D<<k), D | ((A^D)<<k)])
    assert sum(all((r&w).bit_count()%2 == 0 for r in rows)
               for w in range(1<<(2*k))) == 4

def count(d,c):
    ans = 0
    for z in range(isqrt(d//c)+1):
        for x in range(isqrt((d-c*z*z)//2)+1):
            r = d-c*z*z-2*x*x
            if isqrt(r)**2 == r:
                ans += (1+(z>0))*(1+(x>0))*(1+(r>0))
    return ans

for d,a,b in [(1,2,2),(2665,128,80),(6601,192,112),
              (10465,192,112),(429065,2176,1056)]:
    assert (count(d,8),count(d,32)) == (a,b) and 2*b != a
print("All eight character checks passed.")
```
