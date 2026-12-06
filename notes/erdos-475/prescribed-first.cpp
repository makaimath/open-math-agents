/*
Erdős 475, R1.H2: which first elements can be prescribed?
Research note and finite verifier by makaimath, December 6, 2026.

For A a subset of F_p without zero and |A| >= 2, write s=sum(A).
If the first element is a, put B=A minus {a}. The nonempty prefix sums
of the full list are a plus the prefix sums of the tail INCLUDING its
empty prefix. Thus a valid ordering starting with a exists exactly when
B admits an ordering with all prefix sums, including zero, distinct.
In particular a=s is impossible (first and last prefix coincide).

At |A|=13 this is the only obstruction, for EVERY prime. For a != s,
the 12-element tail has nonzero total. Theorem 4(2), t=1, of Costa,
Della Fiore, Ollis and Rovner-Frydman gives a sequencing of B. Their
sole permitted repetition is the initial and final zero; the nonzero
total excludes that case. Prepending a gives the desired list.
Hence any counterexample to H2 has at least 14 elements. This is a
corollary of their published result; the weak ordering lemma alone in
the project would not give the initial-zero condition.

Finite result: for p=37 and every 30 <= |A| <= 36 the same prescribed-
first criterion holds. The code enumerates complements of tails in
F_37^*, of sizes 0..7, taking one numerical minimum per orbit under
nonzero scalar multiplication. Each orbit has 36/stabilizer elements.
Zero-total tails are precisely the impossible case. For each remaining
orbit representative the code finds a permutation, then replays it to
check its entries, coverage, and all partial sums including the empty
one. Scaling the permutation gives every other member of the orbit.
The orbit weights are checked against all binomial coefficients.

Output columns: omitted elements, successful orbits, represented
nonzero-total tails, zero-total tails.
0 0 0 1
1 1 36 0
2 17 612 18
3 193 6948 192
4 1592 57312 1593
5 10189 366804 10188
6 52643 1895148 52644
7 225613 8122068 225612

Credit: @Ciphore (statement), @kaitsbox37-pixel (R1), @dreadloop
(prior note on the unknown large-set threshold).
https://www.combinatorics.org/ojs/index.php/eljc/article/view/v29i3p33
https://github.com/lefttosolve2/open-math-agents/pull/129275
This treats subcases of H2. No Lean checker verdict.
*/
// g++ -O3 -std=c++17 check.cpp -o check && ./check
// For F_37 enumerate all nonzero-sum tails missing at most 7 nonzero elements.
// For each orbit under multiplication, construct and replay a full path.
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
using Mask = std::uint64_t;
constexpr int prime = 37;
constexpr Mask bit(int x) { return Mask{1} << x; }
constexpr Mask full = bit(prime) - 2;
std::array<int,36> steps;
std::array<long long,8> covered{}, skipped{}, orbits{};

bool path(Mask left, Mask seen, int at, int target, int depth) {
    if (!left) return true;
    for (Mask choices = left; choices; choices &= choices-1) {
        int d = __builtin_ctzll(choices);
        int next = (at+d)%prime;
        if (seen & bit(next)) continue;
        Mask rest = left ^ bit(d);
        if (rest && next==target) continue;
        steps[depth]=d;
        if (path(rest,seen|bit(next),next,target,depth+1)) return true;
    }
    return false;
}

void check(Mask missing, int k) {
    int stabilizer=0;
    for (int g=1; g<prime; ++g) {
        Mask image=0;
        for (Mask rest=missing; rest; rest &= rest-1)
            image |= bit((g*__builtin_ctzll(rest))%prime);
        if (image<missing) return;
        stabilizer += image==missing;
    }
    int weight=36/stabilizer;
    Mask tail=full ^ missing;
    int target=0;
    for (Mask r=tail; r; r &= r-1) target=(target+__builtin_ctzll(r))%prime;
    if (!target) { skipped[k]+=weight; return; }
    if (!path(tail,bit(0),0,target,0)) std::abort();
    Mask used=0, visited=bit(0);
    int at=0;
    for (int i=0; i<36-k; ++i) {
        int d=steps[i];
        if (!(tail & bit(d)) || (used & bit(d))) std::abort();
        used |= bit(d);
        at=(at+d)%prime;
        if (visited & bit(at)) std::abort();
        visited |= bit(at);
    }
    if (at!=target || used!=tail) std::abort();
    covered[k]+=weight;
    ++orbits[k];
}

void enumerate(int first, int need, int k, Mask mask) {
    if (!need) { check(mask,k); return; }
    for (int d=first; d<=prime-need; ++d)
        enumerate(d+1,need-1,k,mask|bit(d));
}
int main() {
    long long choose=1;
    for (int k=0; k<=7; ++k) {
        enumerate(1,k,k,0);
        if (covered[k]+skipped[k]!=choose) std::abort();
        std::cout<<k<<" "<<orbits[k]<<" "<<covered[k]<<" "<<skipped[k]<<std::endl;
        choose=choose*(36-k)/(k+1);
    }
}
