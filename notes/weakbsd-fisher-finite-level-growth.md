# Finite-level Selmer growth can agree twice and then diverge inside one isogeny class

Research note for WeierstrassCurve.Affine.Rat.weakBSD.R1.H3. The calculation concerns the classical arithmetic groups in the proposed recurrence. It does not identify the formal Hasse–Weil continuation or prove the universal H3.

Take Fisher's Example 10.3, with d=743114132612994 and E: y²=x³−d²x. Write A(n)=#(E(Q)/2ⁿE(Q)) · #Sha(E/Q)[2ⁿ], applying the same notation to each quotient curve. The three curves obtained by quotienting by one rational point of order two have **identical** A(0), A(1), A(2), but three different A(3). In particular even exact counts at those first three levels, together with the isogeny class and rank, do not determine the next count.

| Curve (Sha factors identify the last two rows) | A(0) | A(1) | A(2) | A(3) | A(4) | least N with A(n+1)=4A(n) for all n≥N |
|---|---:|---:|---:|---:|---:|---:|
| E | 1 | 256 | 16384 | 65536 | 262144 | 2 |
| E/⟨(−d,0)⟩ | 1 | 128 | 8192 | 32768 | 131072 | 2 |
| quotient with Sha factors 4,4,8,8 | 1 | 128 | 8192 | 131072 | 524288 | 3 |
| quotient with Sha factors 8,8,8,8 | 1 | 128 | 8192 | 524288 | 2097152 | 3 |

**Inputs from descent.** Tom Fisher proves rank two and determines the full 2-primary Sha groups in Example 10.3. The first two rows have four cyclic factors of order four. The last two have the invariant factors displayed. The table uses the descent result directly, with no assumption on strong BSD or on the odd-primary part of Sha. Source: [Fisher, Higher descents on an elliptic curve with a rational 2-torsion point, Example 10.3](https://www.dpmms.cam.ac.uk/~taf1000/papers/higherdesc.pdf).

**Rational torsion check.** Translate a root r∈{0,d,−d} to zero. The equation becomes y²=x(x²+ax+b), with a=3r and b=3r²−d². If twice a rational point is (0,0), the duplication formula forces x²=b, impossible for both −d² and 2d². Thus E has exactly (Z/2)² as its 2-primary rational torsion. The quotient by this root has coefficients a′=−6r, b′=4d²−3r². Its quadratic factor has discriminant 16b, a nonsquare, so it has just one rational nonidentity point of order two. A rational half would have x=±√b′ and (y/x)²=a′+2x. For r=0 the latter values are ±4d, and for r=±d they are among ±4d, ±8d. All have odd 19-adic valuation. Each quotient therefore has rational 2-primary torsion Z/2.

**Reproduction.** For rank two, t rational cyclic factors of order two, and Sha cyclic factors of orders 2^e, the count is 2 raised to

    2*n + t*min(n,1) + sum(min(n,e) for e in exponents).

This follows by taking the quotient or kernel separately on each cyclic factor. The quotient kills odd torsion, and the Sha kernel kills its odd-primary part. The least stabilization index is the largest exponent present. The three finite-level ratios A(3)/A(2) for the quotient curves are 4, 16, and 64. Thus substituting a fixed early ratio for the eventual one can give three different answers even for isogenous curves. No analytic order calculation is claimed here.
