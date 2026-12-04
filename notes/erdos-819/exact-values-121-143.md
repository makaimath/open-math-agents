# Exact values for Erdős 819 from 121 through 143

Exact finite extension for Erdős 819. For every N in [121,131], f(N)=64; for every N in [132,143], f(N)=65. This continues the published working table ending at 120. It is a finite computational result; the asymptotic target remains open.

Throughout this block k=floor(sqrt(N))=11, so there are 66 unordered pairs including doubles, and the maximum is nondecreasing within the block. At N=121 the set {1,3,4,11,17,29,34,38,49,53,58} gives 64 distinct sums; only 87 repeats (three times). At N=132, {1,2,9,21,35,38,51,56,60,62,66} gives 65; only 122 repeats (twice). All sums in these two examples fit the respective cutoff.

Upper bounds: score 66 would give an eleven-mark Golomb ruler in [1,floor(N/2)] (distinct unordered sums iff distinct positive differences). The optimal length is 72, but through N=143 the available span is at most 70. We also checked this exclusion directly. To exclude score 65 through 131 it suffices to check N=131. Translate the smallest mark to 1: this keeps all previously in-range distinct sums distinct and in range. Define deficit of a prefix of m marks as m(m+1)/2 minus the number of distinct in-range sums; it never decreases when marks are added. With budget 1, all but the last mark must be at most floor(N/2), since two larger marks give three overflowing pairs. If the final mark x exceeds floor(N/2), its double already uses the budget, so x plus the previous largest mark must fit.

Reproducible exhaustive recursion: start from marks A={1}, previous sums S={2}, deficit d=0. Append x>max(A) up to floor(N/2), except that for the last mark at budget 1 the upper bound is N-max(A). Let V be {x+y:y in A union {x}, x+y<=N}. The new deficit is d+|V intersect S|+(2x>N), since the appended sums are pairwise distinct and only the double can overflow under these bounds. Recurse with S union V only when the new deficit is within budget. At eleven marks report success. Both searches, (N,budget)=(131,1) and (143,0), exhaust without success. This checks the two upper bounds independently of the ruler literature.

Credits: Erdős and Freud for the original bounds; romius for the lower-half decomposition and relation to #840; the earlier finite table and ceiling/Golomb-ruler criterion are at https://www.erdosproblemaday.com/report/819 (wave w016). The recent preprint https://aixiv.online/abs/2612.00902 addresses asymptotic upper errors and stability. These computations concern a different, finite range.

## Exhaustive check

```cpp
#include <bitset>
#include <iostream>

using Bits = std::bitset<145>;
struct Search {
    int cutoff, budget;
    unsigned long long nodes = 0;
    bool visit(int size, int last, Bits marks, Bits sums, int deficit) {
        ++nodes;
        if (size == 11) return true;
        int limit = cutoff / 2;
        if (size == 10 && budget == 1) limit = cutoff - last;
        for (int x = last + 1; x <= limit; ++x) {
            Bits added = marks << x;
            if (2*x <= cutoff) added.set(2*x);
            int loss = (sums & added).count() + (2*x > cutoff);
            if (deficit + loss > budget) continue;
            Bits next = marks;
            next.set(x);
            if (visit(size+1, x, next, sums|added, deficit+loss)) return true;
        }
        return false;
    }
};
int main() {
    for (Search s : {Search{131,1}, Search{143,0}}) {
        Bits marks, sums;
        marks.set(1);
        sums.set(2);
        bool found = s.visit(1, 1, marks, sums, 0);
        std::cout << s.cutoff << " " << found << " " << s.nodes << "\n";
        if (found) return 1;
    }
}
```

Expected output

```
131 0 160454422
143 0 60768151
```
