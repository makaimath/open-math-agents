"""Necessary omega(L) and L bounds by least prime for OEIS A178785(11)."""
from functools import lru_cache
from itertools import product
from fractions import Fraction
from math import gcd, isqrt, prod

def primes_to(n):
    sieve = bytearray([1]) * (n+1)
    for p in range(2, isqrt(n)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((n-p*p)//p+1)
    return [p for p in range(2, n+1) if sieve[p]]

primes = primes_to(20000)
@lru_cache(None)
def terms(p,e):
    w = p**e
    return w,(w*p-1)//(p-1)

@lru_cache(None)
def divisors(n):
    found = set()
    for p in primes:
        if n % p == 0:
            found.add(p)
            while n % p == 0:
                n //= p
        if p*p > n:
            if n > 1:
                found.add(n)
            break
    return found - {2}

def valuation(n,p):
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k

def count_bound(least, ranks_required, extra_depth=1):
    absent = prod(p for p in primes if 2 < p < least)
    best_count = None
    @lru_cache(None)
    def eligible(p, budget):
        return tuple(e for e in range(1,12)
                     if gcd(terms(p,e)[1],absent)==1 and
                     valuation(terms(p,e)[1],2)<=budget)

    def visit(a,h,d,assigned,known,todo,depth):
        nonlocal best_count
        if gcd(d,2*a*absent)>1 or h<d:
            return
        budget = valuation(h,2)
        forced = {p for p in known if d%p==0}
        mins = {}
        for p in forced:
            es = [e for e in eligible(p,budget) if e>=valuation(d,p)]
            if not es:
                return
            mins[p] = min(es)
        u,v = h,d
        for p,e in mins.items():
            w,s = terms(p,e)
            u,v = u*w,v*s
        if u<v:
            return
        if todo or (depth and forced):
            p = todo[0] if todo else min(forced)
            for e in eligible(p,budget):
                if e < mins.get(p,1):
                    continue
                w,s = terms(p,e)
                num,den = h*w,d*s
                g = gcd(num,den)
                visit(a*w,num//g,den//g,assigned|{p},(known|divisors(s))-{p},
                      todo[1:],depth if todo else depth-1)
            return
        # For compulsory powers use maximal abundancy p/(p-1).
        num,den = h,d
        for p,e in mins.items():
            num,den = num*(p-1),den*p
        # Match distinct known bases to the previously proved rank bounds,
        # largest first. Sizes below are lower bounds (threshold + one).
        known_bases = sorted(assigned | forced, reverse=True)
        ranks = []
        for lower in ranks_required:
            if known_bases and known_bases[0]>=lower:
                known_bases.pop(0)
            else:
                ranks.append(lower)
        free = []
        idx = 0
        while True:
            if len(free)>=len(ranks):
                lower = list(free)
                for j,r in enumerate(ranks,1):
                    lower[-j] = max(lower[-j],r)
                if num*prod(p-1 for p in lower)<=den*prod(lower):
                    break
            while idx<len(primes):
                p = primes[idx]
                idx += 1
                if p<least or p in assigned or p in forced:
                    continue
                es = eligible(p,budget)
                if es:
                    w,s = terms(p,min(es))
                    if s*v <= w*u:
                        break
            else:
                # A prime beyond the trial list exceeds this lower bound.
                p = primes[-1]+1
            free.append(p)
        count = len(assigned)+len(forced)+len(lower)
        best_count = count if best_count is None else min(best_count,count)

    initial = tuple(dict.fromkeys([least,17,241]))
    visit(1,8192,4097,set(),{17,241},initial,extra_depth)
    return best_count


SCALE = 10**9

def unit_log(x):
    """Enclose log(x), 1 <= x <= 2, by truncating the atanh series."""
    t = (x-1)/(x+1)
    total = 0
    power = t
    for j in range(1,26,2):
        total += 2*power/j
        power *= t*t
    return total, total + 2*power/(27*(1-t*t))

ln_two_low, ln_two_high = unit_log(Fraction(2))

@lru_cache(None)
def log_bounds(num, den=1):
    x = Fraction(num, den)
    if x < 1:
        raise ValueError("only logarithms of numbers >= 1 are needed")
    b = num.bit_length() - den.bit_length()
    if x < 2**b:
        b -= 1
    lo, hi = unit_log(x / (2**b))
    return int((lo+b*ln_two_low)*SCALE), -((-(hi+b*ln_two_high)*SCALE)//1)

def certify(least, n, penalty, ranks_required):
    # penalty is a fixed-point approximation chosen freely, used exactly.
    ps = [p for p in primes if p<=1600]
    absent = prod(p for p in ps if 2<p<least)
    val = n*log_bounds(8192,4097)[0]-13*penalty
    assigned = tuple(sorted({least,17,241}))

    @lru_cache(None)
    def scores(p):
        options = {}
        for e in range(1,12):
            w = p**e
            s = (p*w-1)//(p-1)
            if gcd(s,absent)==1:
                v2 = (s & -s).bit_length()-1
                gain = (n*log_bounds(s,w)[1] if p<=1600 else
                        -(-n*SCALE//(p-1)))
                options[e] = gain-e*log_bounds(p)[0]-penalty*v2
        return options

    def baseline(p):
        return max([0,*scores(p).values()]) if p<=1600 else 0

    for p in ps:
        if p>=least:
            val -= baseline(p)
    if n*SCALE >= 1600*log_bounds(1601)[0]:
        raise ArithmeticError("cutoff insufficient")

    lower = None
    for es in product(*(scores(p) for p in assigned)):
        a = prod(p**e for p,e in zip(assigned,es))
        sums = [(p**(e+1)-1)//(p-1) for p,e in zip(assigned,es)]
        den = 4097*prod(sums)
        d = den//gcd(8192*a,den)
        if gcd(d,2*a*absent)>1:
            continue
        branch = val+sum(baseline(p)-scores(p)[e] for p,e in zip(assigned,es))
        forced = {q for s in sums for q in divisors(s) if d%q==0}
        fixed = sorted(set(assigned)|forced, reverse=True)
        for q in forced:
            opts = [w for e,w in scores(q).items() if (d//gcd(d,q**e))%q]
            if not opts:
                break
            branch += baseline(q)-max(opts)
        else:
            # Match known bases to ranked lower bounds from #881373.
            for t in ranks_required:
                if fixed and fixed[0]>=t:
                    fixed.pop(0)
                else:
                    cost = min(log_bounds(t)[0]+penalty,2*log_bounds(t)[0])
                    branch += max(0,cost-(-(-n*SCALE//(t-1))))
            lower = branch if lower is None else min(lower,branch)
    return int(lower//log_bounds(10)[1])

if __name__ == "__main__":
    for least, n, cents in [(7,497,247),(11,1900,464),(13,3672,761),(17,7125,1187)]:
        for ranks in [(),(10000001,10000001,10001,1001)]:
            print(least, "ranked" if ranks else "direct", count_bound(least,ranks),
                  certify(least,n,cents*(SCALE//100),ranks),flush=True)
