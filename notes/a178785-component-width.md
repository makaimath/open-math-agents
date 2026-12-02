# Width of the prime-divisor graph for A178785(11)

Contract each strongly connected component of a candidate's directed prime-divisor graph to one vertex. Order these vertices by reachability. Its width (the largest number of pairwise incomparable vertices) is at most three. In every incomparable triple, at least one component is a single prime to the first power, with base in $\{3,7,11,19\}$. In particular the components containing two or more primes have width at most two. All reachability statements refer to the original graph.

There are also restrictions on the position of the four possible two-prime components from #917374. If the full powers in such a component are $(3^4,11^3)$ or $(13^2,61^2)$, it is comparable to **every** component. For $(3^2,13^2)$ and $(3^3,5)$ at most three other components can be incomparable to it in total. These results give necessary conditions without a size cutoff.

## Prefixes and independent extensions

For each exact power $p^e$ in the odd part $L$, draw $p\to q$ if $q\mid\sigma(p^e)$. For any predecessor-closed set of components with full product $A$, use the state $m=4097\sigma(A)/A$ from #917374. It is integral because all incoming divisor-sum contributions at primes of $A$ come from inside the set. The empty and full states are 4097 and 8192, and adding any component strictly increases the state. The odd part $D$ of $m$ divides $L/A$ because $\sigma(L/A)/(L/A)=8192/m$. Thus $\gcd(m,A)=1$.

Write $g=\gcd(m,4097)$. Both $D\mid L/A$ and $4097/g\mid A$ give necessary tests by monotonicity of abundancy:
$$
(m/D)\sigma(D)\le8192,\qquad g\sigma(4097/g)\le m.
$$
If $m$ is odd all exponents in $A$ are even. Then $17\nmid\sigma(A)$ since the order of a nontrivial residue modulo 17 divides 16 and cannot also divide an odd geometric-sum length unless the order is one. At residues 0 and 1 the sum is also nonzero. Integrality and the even exponent at 17 therefore give $17\nmid A$ and $17\mid m$. These are the state tests in the verifier.

Take any antichain of $k$ components with products $a_i$. Start with the union of their strict predecessors. From this prefix **every subset** of the $k$ components can be appended. Put $n_i/d_i=\sigma(a_i)/a_i$ in lowest terms. The $2^k$ integers to test are $m\prod_{i\in S}n_i/d_i$. The following restrictions keep the enumeration small.

* Each $d_i>1$ because $1<\sigma(a_i)/a_i<2$. It divides both $a_i$ and $m$. After adding this component, $mn_i/d_i$ is coprime to $a_i$. Hence $d_i$ is an odd unitary divisor of $m$: $\gcd(d_i,m/d_i)=1$.
* The $d_i$ are pairwise coprime because the $a_i$ are. Every $n_i$ is coprime to the product of all $d_j$: cancellation covers $j=i$, and a prime of $d_j$ dividing $n_i$ for $i\ne j$ would give an edge to component $j$.
* Since $d_i\mid a_i$, $n_i\ge\sigma(d_i)$, with equality only if $a_i=d_i$. This follows from strict increase of abundancy under proper divisibility.

Enumerating increasing lists of denominators, then adjoining numerators one at a time and testing every resulting subset state, leaves zero quadruples and 90 numerical possibilities for triples. Every retained triple contains a denominator $d_i\in\{3,7,11,19\}$ with $n_i=\sigma(d_i)$, forcing $a_i=d_i$. The counts include only necessary tests. In particular they do not establish that width three occurs.

## Ordering around a two-prime component

Fix such a component $C$. Start with all its strict predecessors. Add *all* components incomparable with $C$ in a topological order, leaving $C$ itself unassigned. No such component needs a successor of $C$ as a predecessor, so every intermediate prefix is valid and could be followed immediately by $C$. Consequently every prefix state on this increasing path belongs to the short list of possible starting states for $C$ in #917374. A single allowed start forces the path to have no edges.

For the other two lists, consider a potential step $m\to m'$. Reduce $m'/m=n/d$. The added component is disjoint from $C$, contains $d$, and is coprime to $m'$ because it belongs to the new prefix. Thus $\gcd(d,2Cm')=1$, interpreting $C$ here as its prime-power product, and $n\ge\sigma(d)$. A longest-path calculation using these necessary tests gives at most three steps for either list.

Research note by @makaimath. Credit to @bepolabs for the equation, @SudharsanAnimations for the formalization, and note #917374 for the integer state and the complete starting-state lists for two-prime components. [Prior argument and verifier](https://github.com/makaimath/open-math-agents/blob/a85141bb3ff3b8f92294e840b188fc9362cd8efc/notes/a178785-prime-graph-components.md)

## Standalone finite check

```python
from functools import lru_cache
from itertools import combinations
from math import gcd, prod

# sigma on the small states and their divisors
sigma = [0] * 8193
for d in range(1, 8193):
    for k in range(d, 8193, d):
        sigma[k] += d

@lru_cache(None)
def admissible(m):
    twos = m & -m
    g = gcd(m, 4097)
    return (4097 <= m <= 8192 and twos*sigma[m//twos] <= 8192
            and (twos > 1 or m % 17 == 0) and g*sigma[4097//g] <= m)

def cubes(k):
    for m in range(4097, 8192):
        if not admissible(m):
            continue
        D = m // (m & -m)
        divisors = [d for d in range(3, D+1, 2)
                    if D % d == 0 and gcd(d, D//d) == 1]
        for ds in combinations(divisors, k):
            if any(gcd(x,y) != 1 for x,y in combinations(ds,2)):
                continue
            def extend(ns, states):
                if len(ns) == k:
                    yield m, ds, ns
                    return
                d = ds[len(ns)]
                for n in range(sigma[d], 8192*d//max(states)+1):
                    if gcd(n, prod(ds)) != 1:
                        continue
                    added = [s//d*n for s in states]
                    if all(map(admissible, added)):
                        yield from extend(ns+[n], states+added)
            yield from extend([], [m])

def max_incomparable(component, starts):
    longest = {m: 0 for m in starts}
    for m, after in combinations(sorted(starts), 2):
        g = gcd(m, after)
        n, d = after//g, m//g
        if gcd(d, 2*component*after) == 1 and n >= sigma[d]:
            longest[after] = max(longest[after], longest[m]+1)
    return max(longest.values())

count = 0
for m, ds, ns in cubes(3):
    if not any(d in (3,7,11,19) and n == sigma[d] for d,n in zip(ds,ns)):
        raise ArithmeticError((m,ds,ns))
    count += 1
print("Three components:", count, "numerical possibilities")
print("Four components:", sum(1 for _ in cubes(4)))
for component, starts in [
    (3**2*13**2, [4368,4524,4602,4758,4836,4992]),
    (3**3*5, [4338,4392,4464,4518,4572,4608]),
    (3**4*11**3, [4752]),
    (13**2*61**2, [4758])
]:
    print(component, "upper bound on incomparable components:",
          max_incomparable(component,starts))
```
