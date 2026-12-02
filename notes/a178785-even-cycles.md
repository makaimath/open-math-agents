# An even-exponent subgraph with no sources or sinks for A178785(11)

Let $K$ be the product of primes whose exponents in the candidate odd part $L$ are odd. If $K\le 10000$, keep just the vertices $p>31$, $p\ne191$, whose exponents are even. In the induced divisor-sum graph **every retained prime has both a predecessor and a successor among the retained primes**. There are at least 15 such primes. In particular there is a directed cycle entirely among even-exponent primes exceeding 31 and avoiding 191. Each retained prime can reach such a cycle and can be reached from one. The two cycles in this last statement may coincide.

Without any restriction on $K$, the full graph has cycle rank at least two. Here cycle rank means $E-V+c$ for the underlying multigraph with $c$ weak components, retaining the two edges of a reciprocal pair. This unconditional bound concerns linear independence in the undirected cycle space. The directed-cycle conclusion above uses the small-kernel hypothesis.

## Removing the boundary

Write $s(p,e)=\sigma(p^e)$ and draw $p\to q$ when the odd prime $q$ divides $s(p,e)$ at the exact exponent of $p$. Let $B$ be the product of all full powers outside the retained set. Its possible bases are those of $K$, the odd primes through 31, and 191. An absent prime contributes exponent zero. The nine possible $K$ from note #894252 make this a finite boundary even though the retained primes have no upper bound.

Write $R=L/B$. In lowest terms its abundancy is
$$
h/d=8192B/(4097\sigma(B))=\sigma(R)/R.
$$
Every exponent in $R$ is positive and even. The verifier first assigns the odd powers on $K$, requiring $v_2(\sigma(B))=13$ from those powers, then tries zero or a positive even exponent through ten on each other boundary prime. It tracks all forbidden bases, including absences. At each stage the reduced denominator must divide the remaining product and be coprime to forbidden bases. A denominator valuation $j$ requires exponent at least the smallest even integer at least $j$. The product of the abundancies at these minimum exponents cannot exceed the target ratio.

An odd prime $q$ outside $\{3,5,7,11\}$ with $\gcd(q-1,1155)=1$ cannot divide any remaining divisor sum. Indeed its order test for a geometric sum of odd length at most eleven fails, and the residues 0 and 1 give nonzero sums. Hence $q\nmid h$ and $v_q(d)$ is even. These tests from #894252 apply throughout.

* **Source test.** If $p$ has no predecessor in the retained graph, then $p\nmid\sigma(R)$. Its full exponent must equal $v_p(d)$. Try every even positive denominator valuation, remove that prime power's abundancy, and reapply the remaining-product tests.
* **Sink test.** If $p$ has no successor in the retained graph, then $s(p,e)$ is odd and coprime to $R$. It must divide $h$. Pick the prime $t=3,5,7,11$ dividing $e+1$ (use $t=3$ for both $e=2,8$). Then $s(p,t-1)$ divides $h$. Its prime factors are congruent to 1 modulo $t$, except possibly $t$ itself, which occurs at most once: this follows by the order test and the binomial expansion for $p\equiv1\pmod t$. Enumerate divisors of this part of $h$. If a divisor equals $s(p,t-1)$, its integer $(t-1)$st root rounded down is exactly $p$, since $p^{t-1}<s(p,t-1)<(p+1)^{t-1}$. Check the full divisor sum, then remove the power and reapply the tests.

For $K=2821,4011,5921,6303,7189,7657,8953,9331,9373$ in that order, the numbers of surviving boundary assignments before the source and sink tests are $1988,72,115,5,1533,150,4650,318,1463$. None admits either endpoint. These counts refer to assignments passing necessary tests.

Note #896891 gives at least 26 distinct prime bases in this range. Of the ten odd primes through 31, at least one of 3 and 5 is absent by #908025. At most one base of each listed $K$ exceeds 31. Removing the small primes, the odd-exponent primes, and 191 therefore leaves at least $26-9-1-1=15$ vertices. Following predecessors or successors repeatedly in the finite retained graph proves the cycle statements.

## An unconditional rank check

Adjoin a vertex with one arc to each of 17 and 241. All vertices are reachable from these two roots by #925857. The augmented graph is connected and its cycle rank equals the sum over prime vertices of $\operatorname{indeg}(q)-1$. The verifier excludes an augmented rank of at most two. Removing the added vertex and its two arcs decreases cycle rank by at most one.

To check the rank budget, assign the full power at a prime forced by the residual denominator. Record certified odd factors of its divisor sum. Each recorded edge to a previously seen prime uses one unit of excess indegree. At an already assigned prime dividing the residual numerator, at least one additional incoming edge is still owed, by its valuation. These obligations count at distinct heads in addition to the recorded excess. Partial factorization may overlook edges, which only weakens the lower bound.

For a seen but unassigned prime $p$ let $j=v_p(d)$. With no further incoming edge its exponent must be $j$. When $j$ is odd this costs $v_2(p+1)+v_2(j+1)-1$ of the remaining budget $v_2(h)$. Each prime allowed to escape this cost uses at least one additional unit of indegree. Discard the largest costs that the remaining rank budget can cover, then compare the sum of the rest with $v_2(h)$. For every forced prime try exponents one through eleven, pruning by divisibility, abundancy, and the rank obligations. Branching on the forced prime with fewest surviving exponents suffices. Reaching a depth limit, an empty list of known forced primes, or a completed candidate counts as an unresolved branch. The run at rank two returns none.

Research note by @makaimath. Credit to @bepolabs for the equation and @SudharsanAnimations for the formalization. The conditional result uses #894252/#894258 for the kernel list and parity tests, #896891 for the prime count, and #908025 for the exclusion at 3 and 5. The rank argument uses root reachability from #925857. [Kernel-by-15 verifier](https://github.com/makaimath/open-math-agents/blob/7a1c7fa729a2bcd353b18ac99dad7cce1ee99dee/notes/a178785-kernel-by-15.py) · [Root reachability](https://github.com/makaimath/open-math-agents/blob/89114b22aa485b11ab8c6831254b4fdde300d735/notes/a178785-two-step-neighborhood.md)

## Reproduction

Run the following Python 3 program with assertions enabled, SymPy installed, and GNU coreutils `factor` on the path. The conjecture remains open.

```python
from math import gcd, prod
from functools import lru_cache
from itertools import product
from sympy import factorint, divisors, integer_nthroot
kernels = (2821, 4011, 5921, 6303, 7189, 7657, 8953, 9331, 9373)

def sig(p, e):
    return (p ** (e + 1) - 1) // (p - 1)

def starts(k):
    ps = list(factorint(k))
    for es in product(range(1, 12, 2), repeat=len(ps)):
        a = prod((p ** e for p, e in zip(ps, es)))
        s = prod((sig(p, e) for p, e in zip(ps, es)))
        if s & -s != 8192:
            continue
        h = a
        d = 4097 * (s // 8192)
        g = gcd(h, d)
        h //= g
        d //= g
        if h < d or gcd(d, a) > 1:
            continue
        yield (a, h, d)
from subprocess import check_output
from sympy import primerange

@lru_cache(None)
def fac(z):
    fs = Counter()
    for q in trial:
        while z % q == 0:
            z //= q
            fs[q] += 1
        if z == 1:
            break
    if z > 1:
        fs.update(map(int, check_output(['factor', str(z)]).split()[1:]))
    return fs
from collections import Counter
bases = set(primerange(3, 32)) | {17, 241}
for k in kernels:
    bases.update(factorint(k))
trial = set(bases) | {2}
for p in bases:
    for e in range(1, 12):
        trial.update(map(int, check_output(['factor', str(sig(p, e))]).split()[1:]))
trial = sorted(trial)

def isolated(q):
    return q not in (3, 5, 7, 11) and gcd(q - 1, 1155) == 1

def valid(h, d, ban):
    if h < d or gcd(d, 2 * ban) > 1:
        return False
    if any((isolated(q) for q in fac(h))):
        return False
    H, D = (h, d)
    for q, j in fac(d).items():
        e = j + j % 2
        if e > 10 or (j != e and isolated(q)):
            return False
        H *= q ** e
        D *= sig(q, e)
    return H >= D

def step(h, d, p, e):
    H = h * p ** e
    D = d * sig(p, e)
    g = gcd(H, D)
    return (H // g, D // g)

@lru_cache(None)
def candidates(H, t):
    ans = set()
    for s in divisors(H):
        p = int(integer_nthroot(s, t - 1)[0])
        if p > 31 and p % 2 and (sig(p, t - 1) == s) and (len(fac(p)) == 1) and (fac(p)[p] == 1):
            ans.add(p)
    return ans

def solve(k, B):
    small = list(primerange(3, B + 1)) + [191]
    end = Counter()

    def exclude_sinks(h, d, ban):
        if h == d:
            raise ValueError('end')
        for t in (3, 5, 7, 11):
            mask = prod((q ** (min(j, 1) if q == t else j) for q, j in fac(h).items() if q == t or q % t == 1))
            for p in candidates(mask, t):
                if ban % p == 0:
                    continue
                for e in (2, 8) if t == 3 else (t - 1,):
                    if h % sig(p, e):
                        continue
                    H, D = step(h, d, p, e)
                    assert not valid(H, D, ban * p), (k, p, e)

    def seeds(h, d, ban, ps):
        if not ps:
            end['profiles'] += 1
            for q, j in fac(d).items():
                if j % 2 == 0:
                    H, D = step(h, d, q, j)
                    assert not valid(H, D, ban * q), (k, q, j)
            exclude_sinks(h, d, ban)
            return
        p, *rest = ps
        for e in (0, 2, 4, 6, 8, 10):
            H, D = step(h, d, p, e)
            if valid(H, D, ban * p):
                seeds(H, D, ban * p, rest)
    for a, h, d in starts(k):
        if valid(h, d, k):
            seeds(h, d, k, [p for p in small if k % p])
    print(k, end["profiles"], "profiles with neither source nor sink possible", flush=True)
sm = list(primerange(3, 2000))

@lru_cache(None)
def info(p, e):
    w = p ** e
    s = (w * p - 1) // (p - 1)
    r = s // (s & -s)
    fs = set()
    for q in sm:
        if q * q > r:
            break
        if r % q == 0:
            fs.add(q)
            while r % q == 0:
                r //= q
    if 1 < r and r.bit_length() <= 85:
        fs.update(map(int, check_output(['factor', str(r)]).split()[1:]))
    return (w, s, fs)

def run(K, depth):
    stats = Counter()

    def visit(a, h, d, seen, c, used, level):
        if h <= d or d == 1:
            return h == d
        debt = {p for p in used if h % p == 0}
        left = K - c - len(debt)
        if left < 0:
            return False
        options = []
        u, v = (h, d)
        forced = seen - used
        budget = (h & -h).bit_length() - 1
        cost = []
        for p in forced:
            j = 1
            z = d // p
            while z % p == 0:
                z //= p
                j += 1
            if j > 11:
                return False
            if j % 2:
                cost.append((p + 1 & -(p + 1)).bit_length() - 1 + (j + 1 & -(j + 1)).bit_length() - 2)
        if sum(sorted(cost)[:max(0, len(cost) - left)]) > budget:
            return False
        for p in forced:
            cs = []
            for e in range(1, 12):
                w, s, fs = info(p, e)
                H = h * w
                D = d * s
                g = gcd(H, D)
                H //= g
                D //= g
                if H < D or gcd(D, 2 * a * p) > 1:
                    continue
                C = c + len(seen & fs)
                if C + sum((H % q == 0 for q in used | {p})) > K:
                    continue
                cs.append((a * w, H, D, seen | fs, C, used | {p}))
            if not cs:
                return False
            w = cs[0][0] // a
            u *= w
            v *= (p * w - 1) // (p - 1)
            if u < v:
                return False
            options.append((len(cs), p, cs))
        if not options or level == 0:
            stats['open'] += 1
            return True
        stats['nodes'] += 1
        return any((visit(*z, level - 1) for z in min(options)[2]))
    result = visit(1, 8192, 4097, {17, 241}, 0, set(), depth)
    assert not result
    print('Augmented cycle rank exceeds', K, flush=True)
if __name__ == '__main__':
    run(2, 40)
    for k in kernels:
        solve(k, 31)
```
