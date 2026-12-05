# Sharp even-order maximum for prime-line-graph midpoint cores

Let n≥24 be even. In the affine span of a regular (n−1)-simplex retain the centroid and the midpoints indexed by a connected nonbipartite spanning graph G with prime line graph. Count distinct inclusion-maximal isosceles supersets of the fixed core. Put s=(n−4)/2 and let I(a) be the largest product of positive integer parts summing to a, with I(0)=1. The maximum over G is

* I(s)+2 for odd s;
* max{I(s)+2, I(s/2)²+3} for even s.

Only n retained midpoints are needed to attain this maximum.

Proof. Use the bridge supports and full-support cuts of #1450559 and #1454743. The total count is A+m+p, where A counts bridge antichains, m counts nonbridge deletions yielding a connected balanced bipartite graph, and p counts orthogonal pairs of their balanced sign vectors. Those pairs form a matching. Every maximal bridge support is balanced and misses any fixed odd cycle C. After setting these disjoint maximal supports aside, let 2h be the number of remaining vertices. Thus h≥2. The integer-partition forest bound of #1458850 gives A≤I(n/2−h).

In fact m≤h. If m≥2, all m cuts lie on C. Assign off-cycle vertices to their first cycle vertex along a rooted forest leading to C, so each maximal bridge support attaches as a whole. For two successive cuts the product of their sign vectors changes exactly at those two edges, thus is constant on each of their two arcs including attached trees (see #1454743). Both vectors have sum zero; since they agree on one arc and disagree on the other, each vector has sum zero on each arc separately. Each maximal bridge support contributes zero to its arc. Each of the m consecutive arcs therefore contains a positive even number of remaining vertices: it contains at least one cycle vertex. This gives m≤h, also trivial for m≤1.

Write j=h−2. For j≥1 the count is at most I(s−j)+3(j+2)/2 ≤ I(s)+2. Indeed I(a+1)−I(a)≥3 for a≥5 by the usual optimal partition into 2s and 3s. If s−j≥5 the loss is ≥3j. Otherwise I(s−j)≤4 while I(s)≥3s for s≥10 (start at I(10)=36). Both estimates imply the inequality.

For h=2, m≤2. Without a pair the count is at most I(s)+2. With a pair, orthogonality forces both arcs between its cuts, including their attached vertices, to have size n/2. Each arc has exactly two remaining vertices by the preceding argument. Its maximal bridge supports consequently use (n/2−2)/2=s/2 units of two vertices, requiring even s. Apply the forest bound on each arc separately: A≤I(s/2)². This proves the upper bounds.

For attainment, take triangle 0,1,2 with one leaf at 0. Attach paths of lengths 2a at vertices 0 and 1, where the parts a≥2 total s, placing at least one path at each hub. The line graph is prime by the path construction of #1458850, appending the single leaf last: it sees the old star at 0, which has at least three edges, each meeting an edge outside the star; any edge off 0 meets at most two star edges. Exactly the two triangle edges at 0 are balanced full cuts, since each even path adds zero sign imbalance. The bridge antichain count is the product of the parts. An optimal partition of s gives at least I(s)+2. For even s use an optimal partition of s/2 at each hub. Both arcs then have size n/2, giving a pair and exactly I(s/2)²+3. Both constructions have n edges.

Credits: MBimrose #108597 and Weisenberg for the centered configuration; makaimath #1450559, #1454743 and #1458850 for the counting framework. Informal fixed-core result for Erdős 503.
