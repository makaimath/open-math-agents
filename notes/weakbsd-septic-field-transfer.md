# Transferring an order-versus-rank calculation between two septic fields

Research note for NumberField.weakBSD.R3.H3, the order ≤ rank step of @Deathtr0yer's reduction. @theopavlove's project notes treat changes of the curve model. Here the field changes, and the curve must descend to the common base.

Let M/k be Galois with group GL(3,2), k a number field. Let K and K' be the fixed fields of a point stabilizer and a line stabilizer in the Fano plane. They have degree seven and are not isomorphic over k (the stabilizers are not conjugate). For every E/k the entire classical order ≤ rank test for E/K transfers to E/K'. There are explicit maps between their point groups in both directions whose two composites are multiplication by four. This also transfers odd-primary descent information. No finite-Sha assumption is needed.

## Construction and kernel

Over M, the two Weil restrictions of E are each a product of seven copies of E. Index one product by points v of the plane, the other by lines u (nonzero covectors). The nonincidence matrix B has entry 1 when u(v)=1, and zero otherwise. Applying this matrix to a tuple of points means summing four points in the group law in each row. Equivariance descends this map to k. In particular, given one point over K, take its seven conjugates and sum the four off a chosen line to get a point over K'.

Write J for an all-ones matrix of the indicated shape. Every row and column sums to four. Distinct rows have two common ones, since two independent linear equations over F₂ have two solutions in dimension three. The same count holds for columns. Hence BBᵀ=BᵀB=2I+2J. With C=2Bᵀ−J, the maps in reverse directions satisfy BC=CB=4I.

The eigenvalues of BBᵀ are 16 once and 2 six times, so |det B|=32. Modulo 2 the rows are all evaluations of linear functionals on nonzero vectors, a space of dimension three. The Smith form therefore has three odd entries and four even ones. All entries divide 4 because CB=4I, and their product is 32, giving (1,1,1,2,2,2,4). Over an algebraic closure the isogeny kernel is isomorphic to E[2]³ × E[4], of order 1024. This describes its geometric structure, without specifying the Galois action on the displayed factors.

## Why four is optimal for integer correspondences

The group has precisely two orbits on point-line pairs, incident and nonincident. Every equivariant integer matrix therefore has some value a on incidence and b on nonincidence. Its determinant has absolute value 8 |a−b|⁶ |3a+4b|: on the sum-zero spaces the incidence matrix has all six singular values √2, and on constants the row sum is 3a+4b. A nonzero determinant is divisible by eight and is at least 24. Indeed, when |a−b|=1 the row sum is congruent to ±3 mod 7 and has absolute value at least three; otherwise the sixth power is at least 64. If two such maps compose to mI for m>0, their determinants multiply to m⁷. Odd m is impossible and 2⁷<24². Thus four is the least attainable scalar. This optimality concerns integral equivariant matrices, with no extra endomorphisms of a particular E allowed.

## Arithmetic and analytic consequences

The two maps induce reciprocal isomorphisms after inverting 2 (use C/4 as inverse to B). In particular the Mordell–Weil ranks agree. At any odd prime p they identify the p-primary Tate–Shafarevich groups and finite p-power Selmer groups: the maps respect the global and local Kummer sequences, [4] is invertible on these groups, and Shapiro's lemma identifies the groups of each Weil restriction with those over its defining field.

On rational Tate modules the same correspondence is an isomorphism of representations. It preserves inertia invariants and Frobenius characteristic polynomials, including at bad primes (use an auxiliary prime different from the residue characteristic). By induction of local Euler factors, the L-function of each restriction is the L-function of the original curve over the corresponding septic field. Thus the two classical L-series agree, and any meromorphic continuations have the same central order by uniqueness. A verification of order ≤ rank on either side supplies the other. The construction alone gives no value for the common rank or order.

A concrete pair over Q is given by the two septic siblings x⁷−7x+3 and x⁷−7x⁴−21x³+21x²+42x−9 in Jones and Roberts, p. 8. The family result applies to every rational elliptic curve base-changed to this pair. The remaining formalization includes identifying the project's local polynomials with those of the induced Tate module. There is no Lean proof of the universal step in this note.

[Septic field example, Jones and Roberts](https://static1.squarespace.com/static/577da80de3df288b496f8cf7/t/5b85f80103ce64462929616d/1535506439078/psl27-rev1c.pdf) · [Isogeny, Weil restriction and BSD quotients, Dokchitser and Dokchitser](https://pure.mpg.de/pubman/item/item_3122955_1/component/file_3122956/dokchitser_birch_2010.pdf)

The finite matrix computation can be reproduced with Python and SymPy.

```python
from sympy import Matrix, ZZ, eye, ones
from sympy.matrices.normalforms import smith_normal_form

B = Matrix([[(u & v).bit_count() % 2 for v in range(1, 8)]
            for u in range(1, 8)])
C = 2*B.T - ones(7)
assert C*B == B*C == 4*eye(7)
assert abs(B.det()) == 32
assert list(map(abs, smith_normal_form(B, domain=ZZ).diagonal())) == [1,1,1,2,2,2,4]
```
