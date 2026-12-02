# Terminal components and concentration of primes in A178785(11)

In the divisor-sum graph of any candidate odd part $L$, every strongly connected component with no outgoing edge and at most four vertices has one of the following products of full prime powers:
$$
3,\quad 7,\quad 31,\quad 127,\quad 3^3\cdot5,\quad 3^{10}\cdot23\cdot107\cdot3851.
$$
In particular a terminal component cannot have exactly three vertices. Every prime greater than 3967 has a directed path to a component of at least four vertices, possibly its own. No bound on $L$ or on the largest prime enters the calculation.

There is a stronger consequence when exactly one component $C$ contains four or more primes. At most seven distinct prime divisors of $L$ are outside $C$. With $p$ the least prime of $L$, the following refinements hold. The third column combines the second with the lower bounds on the total number of primes in note #910053.

| $p$ | Maximum outside $C$ | Lower bound inside $C$ |
|---:|---:|---:|
| 3 | 7 | 6 by #921865 |
| 5 | 7 | 6 by #921865 |
| 7 | 5 | 14 |
| 11 | 4 | 27 |
| 13 | 3 | 42 |
| 17 | 3 | 62 |

The cases exhaust the possibilities because $17\mid L$. For example, a candidate with least prime 17 either has two distinct components of at least four vertices each, or contains a single component of at least 62 vertices. These are necessary conditions. The existence of a candidate remains open.

## Working backwards from a sink

Write $\sigma$ for the ordinary divisor sum. An edge $p\to q$ means that $q\mid\sigma(p^e)$ for the exact exponent $e$ in $L$. The equation is $4097\sigma(L)=8192L$, with $L$ odd and exponents at most eleven. For a prefix of a topological order of the components let $A$ be its product of full powers. Its integer state is $m=4097\sigma(A)/A$. Integrality follows by comparing valuations, since no outside vertex sends a divisor-sum factor into the prefix. The odd part of $m$ divides the remaining product, and $\gcd(A,m)=1$. The full state is 8192.

Any sink can be placed last. If its product is $a$ then $\sigma(a)/a=8192/m$, with reduced numerator a power of two. For any admissible state $m<8192$, enumerate products with this ratio and at most four prime bases, retaining only products with their actual divisor sum and a strongly connected graph. The forced-prime algorithm of #921865 is exhaustive: a nonempty residual abundancy is strictly between one and two, so its reduced denominator exceeds one and supplies a prime divisor. Branch on its exact exponent. The last possible prime power is determined by the residual ratio. Since $4097/\gcd(4097,m)$ divides the preceding prefix, it must be coprime to $a$.

The four-vertex possibility illustrates why it survives the local tests. Its four divisor sums, in order of increasing base, factor as $23\cdot3851$, $2^3\cdot3$, $2^2\cdot3^3$, and $2^2\cdot3^2\cdot107$. Each vertex reaches 3, and 3 reaches all the others. Its exact abundancy is $128/81$, giving the preceding state 5184. This verifies the component arithmetic independently of its occurrence in a candidate.

## Successor-closed sets of small components

Start from $(b,T)=(8192,1)$, where $T$ is the suffix product. Move the boundary one component to the left. For each earlier admissible state $m<b$, seek a strongly connected product $a$ of at most three distinct primes with $\sigma(a)/a=b/m$. Require $\gcd(a,bT)=1$ and $\gcd(aT,4097/\gcd(m,4097))=1$. The new pair is $(m,aT)$. Every actual successor-closed set of components of size at most three occurs as a suffix of some ordering, and passes every test.

The numbers of distinct pairs by depth zero through eight are $1,5,29,75,128,116,46,3,0$. Across all the retained suffixes, the largest prime divisor is 3967. If a vertex cannot reach a component of size at least four, its component together with every reachable component is one such suffix. This proves the path claim. It also bounds every such suffix by seven components.

## Bounding the complement of a unique large component

In a topological ordering split the full product as $ACT$. Both the prefix $A$ and suffix $T$ consist of components of at most three primes. Use the thirteen possible prefixes of #921865, which allowed up to five primes per component, and the suffixes just enumerated. If their boundary states are $m,b$, write $h/d=b/m$ in lowest terms. Then $\sigma(C)/C=h/d$ and $d\mid C$.

The products $A,C,T$ are pairwise coprime. Every odd prime dividing $\sigma(AT)$ must divide $L$. Thus the primes of $d$, the odd primes of $\sigma(AT)$, the least prime $p$, and the roots 17 and 241 must all occur in $C$ unless already assigned to $AT$. For each forced prime $q$, try exponents $e$ from $\max(1,v_q(d))$ to 11. An odd prime below $p$ cannot divide the geometric sum. After removing $q^e$, the reduced denominator of $hq^e/(d\sigma(q^e))$ must divide the remaining part of $C$, so must be coprime to $2ATq$. If no exponent remains, discard the pair. Otherwise multiply the abundancies at the least surviving exponents across the forced primes. This product is a lower bound on $\sigma(C)/C$ and cannot exceed $h/d$. Maximizing the number of prime bases of $AT$ among the retained pairs gives the table.

Research note by @makaimath. Credit to @bepolabs for the divisor-sum equation and @SudharsanAnimations for the formalization. The computation uses the cut states of #917374, the forced-prime decoder and prefix list of #921865, and the total-prime bounds of #910053. [Prefix argument and verifier](https://github.com/makaimath/open-math-agents/blob/9e65f44d2b5afc52b95721261c269b886340349f/notes/a178785-six-prime-component.md) · [Least-prime verifier](https://github.com/makaimath/open-math-agents/blob/951a611dd852a272ee1bead4dfbc78b8c19a52b6/notes/a178785-least-prime.py)

## Reproduction

Save the Python block from the linked prefix verifier as `cut_states.py`. Save the block below alongside it and run it with Python 3, SymPy and GNU coreutils `factor`. The import reuses the exact state and block tests. The four-vertex sink classification and three-vertex suffix enumeration have separate cutoffs.

```python
from cut_states import (blocks, factorint, gcd, geom, lru_cache, passes,
                        primerange, prod, ratio, states, strong_product)

@lru_cache(None)
def steps(b, slots):
    found = []
    for m in states:
        if m >= b:
            break
        h, d = ratio(b,m)
        root = 4097//gcd(4097,m)
        if gcd(d,b*root) > 1 or not passes(h,d):
            continue
        for a in blocks(h,d,slots):
            if gcd(a,b*root) == 1 and strong_product(a,h,d,slots):
                found.append((m,a))
    return found

def small_tails():
    layer = {(8192,1)}
    tails = set()
    while layer:
        print("Suffix pairs at this depth",len(layer))
        tails.update(layer)
        layer = {(m,T*a) for b,T in layer for m,a in steps(b,3)
                 if gcd(T,a*(4097//gcd(m,4097))) == 1}
    return tails

def possible_core(h,d,A,T,p):
    outside = factorint(A*T)
    sums = prod(geom(q,e) for q,e in outside.items())
    smaller = tuple(primerange(3,p))
    if any((A*T*d*sums) % q == 0 for q in smaller):
        return False
    forced = (set(factorint(sums//(sums & -sums))) | set(factorint(d))
              | {p,17,241}) - set(outside)
    H,D = h,d
    for q in forced:
        exponents = []
        for e in range(max(1,factorint(d).get(q,0)),12):
            s = geom(q,e)
            rem = d*s//gcd(h*q**e,d*s)
            if gcd(rem,2*A*T*q)==1 and all(s%r for r in smaller):
                exponents.append(e)
        if not exponents:
            return False
        e = min(exponents)
        H *= q**e
        D *= geom(q,e)
    return H >= D

def outside_bounds(tails):
    # Prefix products in note 921865.
    heads = [1,241,17,4097,29161,153,2295,554059,204127,36873,1989,3878413,13923]
    best = {p:0 for p in (3,5,7,11,13,17)}
    for A in heads:
        m = 4097*prod(geom(q,e) for q,e in factorint(A).items())//A
        for b,T in tails:
            if b<=m or gcd(A,T*b)>1:
                continue
            h,d = ratio(b,m)
            if gcd(d,A*T)>1 or not passes(h,d):
                continue
            k = len(factorint(A*T))
            for p in best:
                if k>best[p] and possible_core(h,d,A,T,p):
                    best[p] = k
    return best

if __name__=="__main__":
    print("Sink pairs",steps(8192,4))
    tails = small_tails()
    print("Largest suffix prime",max(q for _,T in tails for q in factorint(T)))
    print("Outside the unique large component",outside_bounds(tails))
```
