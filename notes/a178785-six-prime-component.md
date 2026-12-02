# A six-prime component near the start of every ordering for A178785(11)

In the prime-divisor graph of any candidate odd part, **some strongly connected component contains at least six distinct primes**. In every topological ordering the first such component has at most four components before it. The whole graph has at most **173** strongly connected components. Neither bound assumes a cutoff on the odd part or its largest prime.

The small initial region can be described explicitly. Take any predecessor-closed union of components, each of size at most five, and let $A$ be the product of their full prime powers. Its product must occur in the corresponding row below. The table lists necessary possibilities. No entry asserts existence of a full candidate.

| Number of components | Possible products $A$ |
|---:|---|
| 0 | $1$ |
| 1 | $241$, $17$ |
| 2 | $17\cdot241$, $11^2\cdot241$, $3^2\cdot17$, $3^3\cdot5\cdot17$ |
| 3 | $11^2\cdot19\cdot241$, $7\cdot11^2\cdot241$, $3^2\cdot17\cdot241$, $3^2\cdot13\cdot17$ |
| 4 | $7\cdot11^2\cdot19\cdot241$, $3^2\cdot7\cdot13\cdot17$ |

In particular, any source component is either a singleton with full power $17^1$ or $241^1$, or contains at least six primes. Every prime outside $\{3,5,7,11,13,17,19,241\}$ lies in, or is reachable from, a component with at least six primes. For the latter statement, apply the table to the component and all its predecessors if none has size six or greater.

## Why the enumeration covers arbitrarily large primes

The equation is $4097\sigma(L)=8192L$, with $L$ odd and exponents at most 11. Draw $p\to q$ when $q\mid\sigma(p^e)$ for the exact exponent at $p$. For a predecessor-closed prefix $A$, no outside divisor sum contributes at a prime of $A$. Comparing valuations gives the integer $m=4097\sigma(A)/A$. Since $\sigma(L/A)/(L/A)=8192/m$, the odd part of $m$ divides $L/A$ and $\gcd(m,A)=1$. Successive states strictly increase from 4097 to 8192.

Put $t=2^{v_2(m)}$ and $g=\gcd(m,4097)$. The divisibilities $m/t\mid L/A$ and $4097/g\mid A$, together with monotonicity of abundancy under divisibility, give $t\sigma(m/t)\le8192$ and $g\sigma(4097/g)\le m$. If $m$ is odd then all exponents in $A$ are even, so no geometric sum in $\sigma(A)$ is divisible by 17. Indeed, modulo 17 the multiplicative order divides 16 and the geometric sum has odd length at most 11. The residues 0 and 1 give nonzero sums directly. As $v_{17}(4097)=1$ and any exponent in $A$ is even in this case, integrality forces $17\mid m$. These cut tests come from note #917374.

For an extension $m\to b$, reduce $b/m=h/d$. Its component product $a$ satisfies $\sigma(a)/a=h/d$, $d\mid a$, and $\gcd(a,bA)=1$. The ratio at each nonempty stage of decoding $a$ lies strictly between one and two. Thus its reduced denominator exceeds one. Any prime divisor $p$ of that denominator must occur. Branch over its exponent $e=1,\ldots,11$, divide the target by $\sigma(p^e)/p^e$, reduce, and continue with one fewer prime slot. Discard a branch if the residual denominator shares $p$ or is even. A residual ratio of one encodes the empty product. With one slot left, the denominator must be $p^e$ and $h-d=(d-1)/(p-1)$ determines the base directly.

Two shortcuts avoid factoring some large denominators. For a nonempty residual product with at most $k$ prime bases and least prime $p$, its reciprocal abundancy satisfies $d/h>(1-1/p)^k\ge 1-k/p$. Thus $p<kh/(h-d)$. One may try all primes up to the resulting integer bound. With two slots left, either $d$ is a power of one prime with exponent at most eleven, or it contains both bases and one is below that bound. The program may try composite bases as well. It factors every surviving product, verifies the exact divisor-sum identity, and checks mutual reachability using the actual primes before extending the prefix. Every genuine component survives these tests.

Starting at $(m,A)=(4097,1)$ gives respectively 1, 2, 4, 4, 2 distinct pairs at depths zero through four and no pair at depth five. No surviving pair has $m=8192$. This proves the large-component requirement even for graphs with fewer than five components.

## Bounding the total component count

For any reduced abundancy $h/d$ of an odd divisor formed from full prime powers, every prime power $p^j\parallel d$ requires exponent at least $j$. When $h$ is odd, every exponent is even, so round $j$ up to the next even integer if necessary. The abundancy of the product of these minimum powers is a lower bound. Exclude any required exponent above eleven.

For odd $h$, call an odd prime $q$ excluded from geometric sums if $q\notin\{3,5,7,11\}$ and $\gcd(q-1,1155)=1$. An even-exponent sum has an odd length up to eleven. A root different from 0 and 1 modulo $q$ would have order greater than one dividing that length and $q-1$. The residues 0 and 1 also give nonzero sums. Such $q$ cannot divide $h$, and if it divides $d$ its valuation in $d$ must already be even, since there is no cancellation at $q$.

Apply these tests to the prefix ratio $m/4097$, the extension $b/m$, and the suffix $8192/b$. Their three reduced denominators divide disjoint products of full prime powers and hence must be pairwise coprime. There are 1327 cut states passing the prefix and suffix tests. On the increasing graph of allowed transitions, the longest path from 4097 to 8192 has 173 edges. Every actual component contributes one edge, giving the bound. The numerical path need not represent a candidate.

Research note by @makaimath. Credit to @bepolabs for the equation and @SudharsanAnimations for the formalization. This combines the forced-prime decoder (#915071) with the cut states (#917374). The width bound (#919456) concerns incomparable components. [Prior cut-state argument](https://github.com/makaimath/open-math-agents/blob/a85141bb3ff3b8f92294e840b188fc9362cd8efc/notes/a178785-prime-graph-components.md)

## Reproduce

Save the following block as a Python file and run it with Python 3, SymPy, and GNU coreutils `factor` on the path. It prints every retained pair followed by the cut-state count and the longest-path bound.

```python
from functools import lru_cache
from math import gcd, prod
from subprocess import check_output
from collections import Counter
from sympy import integer_nthroot, primerange

small = tuple(primerange(3, 16385))

@lru_cache(None)
def geom(p, e):
    return (p**(e+1)-1)//(p-1)

@lru_cache(None)
def factorint(n):
    return Counter(map(int, check_output(["factor", str(n)]).split()[1:]))

@lru_cache(None)
def one_factor(d):
    return int(check_output(["factor", str(d)]).split()[1])

def choices(h, d, slots):
    limit = (slots*h-1)//(h-d)
    for p in small:
        if d % p == 0:
            return [p]
        if p*p > d:
            return [d]
    if slots == 2 and limit <= 1000000:
        # Either d is a pure prime power, or both remaining primes divide d.
        bases = {d}
        for j in range(2, 12):
            r, exact = integer_nthroot(d, j)
            if exact:
                bases.add(r)
        bases.update(p for p in primerange(small[-1]+1, limit+1) if d % p == 0)
        return bases
    if limit <= 600:
        return (p for p in small if p <= limit)
    return [one_factor(d)]

@lru_cache(maxsize=100000)
def blocks(h, d, slots):
    if h == d:
        return (1,)
    if h < d or d == 1 or d % 2 == 0:
        return ()
    if slots == 1:
        u, rem = divmod(d-1, h-d)
        p = u+1
        if rem or p < 3 or p % 2 == 0:
            return ()
        return (d,) if any(p**e == d for e in range(1,12)) else ()
    found = set()
    for p in choices(h, d, slots):
        for e in range(1, 12):
            w, s = p**e, geom(p,e)
            H, D = h*w, d*s
            if H < D or h % (s & -s):
                continue
            g = gcd(H,D)
            H, D = H//g, D//g
            if gcd(D,p) > 1:
                continue
            for t in blocks(H,D,slots-1):
                if gcd(t,p) == 1:
                    found.add(w*t)
    return tuple(found)

@lru_cache(None)
def strong_product(a, h, d, slots):
    powers = factorint(a)
    if len(powers) > slots or max(powers.values()) > 11:
        return False
    sums = {p: geom(p,e) for p,e in powers.items()}
    if d*prod(sums.values()) != h*a:
        return False
    for start in powers:
        reached = {start}
        for _ in powers:
            reached |= {q for q in powers if any(sums[p] % q == 0 for p in reached)}
        if len(reached) != len(powers):
            return False
    return True

sigma = [0]*8193
for d in range(1,8193):
    for n in range(d,8193,d):
        sigma[n] += d

def admissible(m):
    t, g = m & -m, gcd(m,4097)
    return t*sigma[m//t] <= 8192 and g*sigma[4097//g] <= m and (t>1 or m%17==0)

states = [s for s in range(4097,8193) if admissible(s)]

def layers(slots):
    layer = {(4097,1)}
    depth = 0
    while layer:
        print(depth,len(layer),sorted((m,A) for m,A in layer),flush=True)
        after = set()
        for m,A in layer:
            for b in states:
                if b <= m or gcd(b,A) != 1:
                    continue
                g = gcd(m,b)
                h,d = b//g,m//g
                if gcd(d,b*A) != 1:
                    continue
                for a in blocks(h,d,slots):
                    if gcd(a,b*A) == 1 and strong_product(a,h,d,slots):
                        after.add((b,A*a))
        layer = after
        depth += 1


factors=[[] for _ in range(8193)]
for p in range(2,8193):
    if factors[p]:continue
    for d in range(p,8193,p):
        j=1;tmp=d//p
        while tmp%p==0:tmp//=p;j+=1
        factors[d].append((p,j))

def isolated(p):
    return p not in (3,5,7,11) and gcd(p-1,1155)==1

def passes(h,d):
    if h==d:return True
    if d%2==0 or d==1:return False
    if h%2 and any(isolated(p) for p,j in factors[h]):return False
    H,D=h,d
    for p,j in factors[d]:
        e=j+(h%2)*(j%2)
        if e>11 or (h%2 and isolated(p) and e!=j):return False
        H*=p**e;D*=geom(p,e)
    return H>=D

def ratio(b,m):
    g=gcd(b,m);return b//g,m//g
def longest():
    pool=[m for m in states if passes(*ratio(m,4097)) and passes(*ratio(8192,m))]
    dp={4097:0}
    for b in pool[1:]:
        tail=b//(b&-b)
        for m in pool:
            if m>=b:break
            if m not in dp:continue
            pre=4097//gcd(m,4097);h,d=ratio(b,m)
            if gcd(pre,tail)!=1 or gcd(d,pre*tail)!=1:continue
            if passes(h,d):dp[b]=max(dp.get(b,0),dp[m]+1)
    print(len(pool),dp[8192])

if __name__ == "__main__":
    layers(5)
    longest()
```
