# A finite search bound at fixed feedback vertex number

Let beta be the least number of arcs whose deletion makes a finite oriented graph acyclic, and gamma the number of unordered nonadjacent vertex pairs. Assume there is no directed triangle. If deleting a set T of t vertices leaves an acyclic graph H, write g for the number of missing pairs inside H and e(T) for the number of arcs inside T. Then

    beta <= t floor((sqrt(8g+1)-1)/2) + e(T).

In particular, the Chudnovsky-Seymour-Sullivan bound 2 beta <= gamma holds whenever gamma >= 10 t². If it fails at feedback vertex number at most t, it already fails on a strongly connected graph with fewer than 20 t² vertices and feedback vertex number at most t. For t=2 the search bound improves to at most 58 vertices.

Proof. Fix any topological order of H. For v in T, mark its outneighbors in that order O and its inneighbors I. The fewest backward arcs between v and H when v is inserted into a gap is k=min_gap (#O on the left + #I on the right). There are at least k marks O by considering the final gap. For j=1,...,k take the gap immediately before the jth O. At least k-j+1 marks I must follow that O. Every such O-before-I pair is missing: a forward arc would close a triangle through v, and a reverse arc contradicts topological order. Distinct O indices count disjoint pairs. Thus g >= k(k+1)/2.

Choose the best gap separately for each vertex of T, breaking ties within a gap arbitrarily. All costs against H are preserved simultaneously. At most e(T) further arcs are backward, since these have both ends in T. Deleting all backward arcs proves the formula. No disjointness of missing pairs across different vertices of T is assumed.

Since g<=gamma and e(T)<=t(t-1)/2, it suffices that 2t sqrt(2 gamma)+t²<=gamma. For gamma>=10t² this follows from 2 sqrt(2/10)+1/10<1 (t=0 is immediate). To extract a finite obstruction, beta adds over strongly connected components and gamma is at least the sum of their missing-pair counts. A violating component exists and inherits a feedback vertex set of size at most t. In that component every vertex has a nonneighbor: a vertex adjacent to all others splits them into in- and outneighbors, with no arc from an outneighbor to an inneighbor by the triangle condition. Hence there is no cycle through it, impossible in a nontrivial strongly connected component. Counting missing-pair endpoints gives |V|<=2 gamma.

For t<=2 a violating component has gamma<40, and the integer bound gives gamma < 4 floor((sqrt(8 gamma+1)-1)/2)+2. For gamma=30,...,35 the right side is 30; for gamma=36,...,39 it is 34. Thus gamma<=29 and |V|<=58. The finite search itself is outstanding. The unrestricted conjecture remains open.

Credit: Chudnovsky, Seymour and Sullivan for the conjecture; chenran818 (#969419, #970349) for the one-vertex insertion argument. The triangular count uses all k outneighbors and allows simultaneous insertion of an arbitrary feedback vertex set. Informal research note.
