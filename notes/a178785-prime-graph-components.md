# Small strongly connected components for A178785(11)

For a hypothetical odd part $L$, form a directed graph on its prime divisors. Draw $p\to q$ when $q$ divides $\sigma(p^f)$ for the exact power $p^f$ in $L$. There are no self-loops. A strongly connected component is a maximal set of primes mutually reachable along directed paths.

**At most one component can have exactly two vertices.** Its full prime powers must be one of
$$
(3^2,13^2),\quad (3^3,5),\quad (3^4,11^3),\quad (13^2,61^2).
$$
Every prime exceeding 4057 belongs to a component with at least three vertices. In particular this holds for both primes above ten million from note #881373; they may be in the same component. These are necessary conditions. A pair may have mutual edges inside a larger component without being subject to the four-pair classification.

## An integer attached to each cut

Order the components topologically, so edges between components run forward. For an initial segment let $A$ be the product of its full prime powers. The equation $4097\sigma(L)=8192L$ gives
$$
T=4097\sigma(A)/A=8192(L/A)/\sigma(L/A).
$$
This is an integer: for each prime in $A$, no prime outside the segment sends a divisor-sum factor to it, so its full valuation in $L$ comes from $4097\sigma(A)$. Each component strictly increases $T$ by multiplying it by its abundancy. The empty and full segments have $T=4097$ and $8192$, respectively. The odd part $D$ of $T$ divides $L/A$, by reducing the fraction $8192/T$. In particular $T$ is coprime to $A$ (which is odd).

The following tests only use the state $m=T$. Write $m=2^bD$ and $g=\gcd(m,4097)$. Since $D\mid L/A$, monotonicity of abundancy under divisibility gives $2^b\sigma(D)\le8192$. Since $4097/g\mid A$, likewise $g\sigma(4097/g)\le m$. If $m$ is odd, all exponents in $A$ are even. No divisor sum at an even exponent up to ten is divisible by 17: at bases 0 or 1 modulo 17 this follows by substitution, and otherwise the order would divide both 16 and an odd integer at most 11. Hence $v_{17}(m)=1-v_{17}(A)\ge0$ forces $17\nmid A$ and $17\mid m$.

For a prospective component with prime-power product $a$, put $n/d=\sigma(a)/a$ in lowest terms. Its starting state $m$ is divisible by $d$ and by $\gcd(a,4097)$ (the latter roots are absent from the prefix). The ending state $m'=mn/d$ is at most 8192 and is coprime to $a$. Apply both state tests at both ends.

## A finite bound for a component of two primes

A singleton $p^f$ has $d=p^f$, so $p^f\le8191$. For a component $a=p^f q^e$, $p<q$, mutual edges are necessary. The denominator $d>1$ since the component's abundancy lies strictly between 1 and 2. Also $d\mid a$ and $d\mid m\le8191$, so $p\le8191$. Suppose $q>8191$. Then $d=p^u$ for some $u\ge1$, and $q^e\mid\sigma(p^f)$ by cancellation. Thus $q\le\sigma(p^f)<p^{f+1}-1$. It follows that
$$
\frac p{p-1}<\frac nd<\frac p{p-1}\frac q{q-1}.
$$
For the lower bound use $\sigma(p^f)/p^f=[p/(p-1)](1-p^{-(f+1)})$ and $\sigma(q^e)/q^e\ge1+1/q$. Now $dp\equiv1\pmod{p-1}$, so the gap from $dp/(p-1)$ to the next integer is $(p-2)/(p-1)$. Applying this to $n$ between the scaled endpoints gives $q-1<dp/(p-2)\le3\cdot8191$. The verifier below therefore covers all pairs, with no bound on $L$.

## Why two surviving pairs cannot coexist

The search leaves four exponent-labelled transitions. The following endpoints are extrema over all starting states that pass the tests for each pair.

| Full powers | Largest starting state | Smallest ending state |
|---|---:|---:|
| $3^2,13^2$ | 4992 | 6832 |
| $3^3,5$ | 4608 | 7712 |
| $3^4,11^3$ | 4752 | 7808 |
| $13^2,61^2$ | 4758 | 5238 |

Every transition crosses 5000 strictly. Since the states along a topological order are strictly increasing, two such transitions are impossible. The largest surviving singleton base is 4057. The finite sieve makes no existence claim for its survivors.

Research note by @makaimath. Credit to @bepolabs for the divisor-sum equation, @SudharsanAnimations for the target formalization, and @makaimath #894252 and #915071 for the order obstruction at 17 and the forced-prime reconstruction. The project conjecture remains open.

## Reproduce the finite sieve

Run the following with Python 3.9 or later.

```python
"""Audit one- and two-prime components for OEIS A178785(11). Python 3.9+."""
from functools import lru_cache
from math import gcd, isqrt, lcm

def primes_to(limit):
    return [p for p in range(3,limit+1,2)
            if all(p%j for j in range(3,isqrt(p)+1,2))]

@lru_cache(None)
def geom(p,e):
    return (p**(e+1)-1)//(p-1)

@lru_cache(None)
def admissible(m):
    twos = m & -m
    odd = m//twos
    sigma_odd = sum(i for i in range(1,odd+1) if odd%i==0)
    if twos*sigma_odd>8192 or (twos==1 and m%17):
        return False
    g = gcd(m,4097)
    # The reduced denominator of m/4097 divides the prefix.
    root_sigma = (18 if g%17 else 1)*(242 if g%241 else 1)
    return g*root_sigma<=m

def transitions(a,s):
    g = gcd(a,s)
    d,n = a//g,s//g
    step = lcm(d,gcd(a,4097))
    for m in range(((4097+step-1)//step)*step,8192*d//n+1,step):
        after = (m//d)*n
        if gcd(a,after)==1 and admissible(m) and admissible(after):
            yield m,after

def audit():
    ps = primes_to(24574)
    largest_single = 0
    pairs = {}
    for p in ps:
        if p>8191:
            break
        for f in range(1,12):
            s = geom(p,f)
            if any(transitions(p**f,s)):
                largest_single = max(largest_single,p)
            for q in ps:
                if q<=p or s%q:
                    continue
                for e in range(1,12):
                    z = geom(q,e)
                    if z%p:
                        continue
                    states = list(transitions(p**f*q**e,s*z))
                    if states:
                        pairs[p,f,q,e] = states
    print("Largest base at a surviving singleton:",largest_single)
    for pair,states in sorted(pairs.items()):
        print(pair, states)
    if any(not (m<5000<n) for states in pairs.values() for m,n in states):
        raise ArithmeticError("a surviving transition misses 5000")

if __name__=="__main__":
    audit()
```
