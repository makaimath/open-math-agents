# No candidate odd part through 10^120 for A178785(11)

Uniform size bound for A178785(11). Every candidate odd part L satisfies L>10^120. Thus every candidate 2^12 L has at least 124 decimal digits. The exclusion covers every factorization of L, including when 3 and 5 are absent. Existence above this bound remains open.

Credit to @bepolabs for 4097 sigma(L)=8192 L, @SudharsanAnimations for the formalization, and @makaimath #881373/#881378/#881390 for the unconditional ordered prime bounds (10^7,10^7,10^4,10^3). Those bounds supply the starting inequalities for a new bounded search.

Suppose L<=N=10^120. For the product a of prime powers assigned their exact exponents, write L=aR and reduce h/d=8192a/(4097 sigma(a))=sigma(R)/R. Then d divides R, is odd, and is coprime to a. In particular ad<=N. For every identified pending q^e exactly dividing d, e<=11 and sigma(q^e)/q^e is a lower bound for that prime's contribution to h/d.

Remove all pending prime powers from d and call the remaining integer t. Let K be the primes assigned or pending. In descending order, match the four rank bounds against K. If a rank still needs an additional prime outside K, multiply a running lower bound M by that rank threshold. The part of R supported outside K must be at least M and is divisible by t. Hence L >= a(d/t) max(M,t). Taking the maximum avoids counting the same unknown prime twice.

When pending primes remain, choose one and try all eleven exponents. If the known factor list runs out, use the size budget to force a new prime: if all factors of R exceeded c, it could have at most k=floor(log_c(floor(N/a))) distinct primes. This implies h/d <= (c/(c-1))^k. If that fails, exhaust every odd prime p<=c coprime to a satisfying 1+1/p<=h/d. When p does not divide d, dp divides R, giving p<=floor(N/(ad)). Test every eligible prime and exponent. Reaching the depth limit or failing to find a cutoff leaves the search unresolved; neither counts as an exclusion.

The Python verifier checks the full search and returns success for N=10^120. Factorization tools provide hints. Each forced factor must divide the relevant divisor sum and pass an exact primality proof. For a large proposed prime n the verifier uses certified powers q^v dividing n-1: a modular-order witness forces q^v to divide r-1 for every prime r dividing n. Once the product of these powers exceeds sqrt(n), n must be prime. The earlier rank hypotheses are separately reproducible in the cited notes. This is a research note on the open conjecture.


```python
from functools import lru_cache
from math import gcd, isqrt, prod
from subprocess import check_output, TimeoutExpired
from sympy import factorint

LIMIT = 10**120
RANKS = (10**7,10**7,10**4,10**3)
small = [p for p in range(3,100001,2) if all(p%i for i in range(2,isqrt(p)+1))]

@lru_cache(None)
def proved_prime(n):
    if n<10**7:
        return n>=2 and all(n%i for i in range(2,isqrt(n)+1))
    if pow(2,n-1,n)!=1:return False
    certified=1
    for q in sorted(factorint(n-1,limit=3000)):
        q=int(q)
        if not (1<q<n and (n-1)%q==0 and proved_prime(q)):continue
        if not any(pow(g,n-1,n)==1 and gcd(pow(g,(n-1)//q,n)-1,n)==1
                   for g in range(2,60)):continue
        rem=n-1
        while rem%q==0:
            rem//=q
            certified*=q
        if certified**2>n:return True
    return False

@lru_cache(None)
def factors(n):
    out=set()
    for q in factorint(n,limit=1500):
        q=int(q)
        if proved_prime(q):out.add(q)
        elif q.bit_length()<=260:
            try:
                parts=check_output(['factor',str(q)],timeout=0.3).split()[1:]
            except (TimeoutExpired,FileNotFoundError):
                continue
            out.update(int(v) for v in parts if proved_prime(int(v)))
    return {q for q in out if q>2 and n%q==0}

@lru_cache(None)
def term(p,e):
    w=p**e
    return w,(p*w-1)//(p-1)

def viable(a,h,d,pending,assigned):
    if a*d>LIMIT or d%2==0 or gcd(a,d)>1 or h<d:return False
    t=d
    left,right=h,d
    for q in pending:
        e=0
        while t%q==0:
            t//=q
            e+=1
        assert e>0
        if e>11:return False
        w,s=term(q,e)
        left*=w
        right*=s
        if left<right:return False
    known=assigned|pending
    need=1
    count=0
    for rank,b in enumerate(RANKS,1):
        if sum(p>b for p in known)+count<rank:
            count+=1
            need*=b
    return a*(d//t)*max(need,t)<=LIMIT

def closed(a,h,d,pending,assigned,depth):
    if not viable(a,h,d,pending,assigned):return True
    if not depth:return False
    optional=not pending
    if optional:
        room=LIMIT//a
        for c in (30,100,300,1000,10000,100000):
            k=0
            v=room
            while v>=c:
                v//=c
                k+=1
            if h*(c-1)**k>d*c**k:break
        else:return False
        choices=[p for p in small if p<=c and a%p and h*p>=d*(p+1)
                 and (d%p==0 or p<=room//d)]
    else:choices=sorted(pending)
    groups=[]
    for p in choices:
        children=[]
        for e in range(1,12):
            w,s=term(p,e)
            b,u,v=a*w,h*w,d*s
            g=gcd(u,v)
            u//=g
            v//=g
            if v%2==0 or gcd(b,v)>1 or u<v or b*v>LIMIT:continue
            more=(pending-{p})|{q for q in factors(s) if b%q}
            z=(b,u,v,more,assigned|{p})
            if viable(*z):children.append(z)
        if not children and not optional:return True
        groups.append(children)
    todo=(z for group in groups for z in group) if optional else min(groups,key=len)
    return all(closed(*z,depth-1) for z in todo)

assert closed(1,8192,4097,{17,241},set(),90)
print("Excluded all odd parts through",LIMIT)
```
