# A pointless cubic over the rationals with a degree-zero class of infinite order

Cameron-Lyons's [statement file](https://github.com/lefttosolve2/open-math-agents/blob/main/statements/mo-369132.lean) gives a counterexample over the real Laurent series field. The construction below works over the rationals and identifies the order of a specific divisor class. It answers [the original question](https://mathoverflow.net/questions/369132) negatively even with the ground field fixed to $\mathbb Q$.

Take the smooth diagonal plane cubic
$$C:\quad X^3+5Y^3-225Z^3=0.$$
Smoothness follows from the three partial derivatives in characteristic zero.

## The obstruction at 5

Let $L/\mathbb Q$ have degree one or three and suppose $C(L)$ contains a point. At any place above 5 let $e$ be the ramification index and normalize the valuation to have value group $\mathbb Z$. The nonzero terms of the equation have valuations congruent to $0,e,2e$ modulo 3. If $3\nmid e$, their minimum is unique, which is impossible in a vanishing sum. In particular $C(\mathbb Q)$ is empty. For a cubic $L$ this forces total ramification at 5 and residue field $\mathbb F_5$.

Such a cubic $L$ cannot be cyclic. In the completion choose a uniformizer $\pi$. The unit $5/\pi^3$ has a cube root by Hensel's lemma because cubing permutes $\mathbb F_5^\times$ and 3 is invertible there. Hence the completion contains a root of $T^3-5$ and equals its root field by Eisenstein's criterion. The completion contains no primitive cube root of unity: its reduction would solve $T^2+T+1=0$ in $\mathbb F_5$, which has no such root. Thus the local cubic is nonnormal, whereas a completion of a Galois number field is Galois over the base completion. Every degree-three point of $C$ therefore has nonnormal cubic residue field and normal closure of group $S_3$.

## A point on no rational line

Put $u=\sqrt[3]{5}$, and take $P=[u^2:2u:1]$. Substitution gives $25+200-225=0$. The ratios generate $\mathbb Q(u)$ and the three coordinates are linearly independent over $\mathbb Q$. No rational line passes through this degree-three closed point. This directly contradicts the conclusion of the project statement.

Let $D$ be the degree-three divisor of conjugates of $P$ and $H$ a rational hyperplane section. The line bundle $\mathcal O_C(D-H)$ is defined over $\mathbb Q$ and has infinite order, as follows.

## Computing the class geometrically

Over an algebraic closure, send $[X:Y:Z]$ to $[X:uY:u^2 Z]$ on the cubic $A^3+B^3=9S^3$. Give the latter its flex origin $O=[1:-1:0]$, so the hyperplane class corresponds to $3O$. The images of the conjugates of $P$ are the orbit of $Q=[1:2:1]$ under
$$g:[A:B:S]\longmapsto[\zeta^2 A:\zeta B:S],$$
where $\zeta$ is a primitive cube root of unity. This order-three automorphism acts freely: its only fixed points in the projective plane are the three coordinate vertices, all off the cubic. Consequently it is translation by a point $T$ of order three. Indeed, if its origin-preserving part $f$ differed from the identity, $1-f$ would be a nonzero endomorphism of the elliptic curve, hence surjective, giving $g$ a fixed point. In the elliptic group the sum of the orbit is $Q+(Q+T)+(Q+2T)=3Q$. Thus the geometric class of $D-H$ is $3Q$.

On the chart $S=1$, the coordinates $x=12/(A+B)$, $y=12(A-B)/(A+B)$ give the Weierstrass model $y^2=x^3-48$ with the chosen flex at infinity. The point $Q$ becomes $(4,-4)$. The chord and tangent law gives $2Q=(28,148)$ and $3Q=(73/9,-595/27)$. By Nagell–Lutz, rational torsion points on this integral short Weierstrass model have integral coordinates. Thus $3Q$ has infinite order, as does the original rational divisor class.

This is a paper disproof. The existing Laurent series example already settles the unrestricted question on paper. The rational example and explicit infinite-order class give a stronger arithmetic conclusion. The noncollinearity argument alone suffices for the formal target.
