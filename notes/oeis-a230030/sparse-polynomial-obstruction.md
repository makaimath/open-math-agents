# An obstruction to sparse polynomial families for A230030

Let D be the nonnegative integers with all base-five digits in {0,1}. Call an integer polynomial f a family if f(5^e)^2 belongs to D for arbitrarily large integers e. The OEIS quartic has constant coefficient 1 and five nonzero terms. The following necessary condition also allows integer coefficients of either sign and arbitrary gaps between exponents.

**Theorem.** Every nonconstant family with constant coefficient 1 has at least four nonzero terms. More generally, for a trinomial family c+bX^u+aX^v with abc nonzero and 0<u<v, necessarily v=2u and 2 ord₅(b)=ord₅(a)+ord₅(c). Write A,B,C for a,b,c with their powers of five removed, retaining their signs. Then A=C and the triple (A,B,C) modulo 25 is either (16,8,16) or (9,17,9). These conditions are necessary only.

**Block criterion.** For any fixed f, the family condition is equivalent to every coefficient of f² belonging to D. Indeed, write M=5^e and take M larger than five times the maximum absolute coefficient plus ten. If a coefficient is negative, take the lowest such one. All lower coefficients fit into their blocks without carries. At the negative position the base-M digit equals M minus the magnitude of the coefficient, so its top base-five digit is 4. If all coefficients are nonnegative, the base-five blocks simply concatenate for sufficiently large e.

**Proof.** From a²,c² in D their unit parts A,C are each ±1 modulo 5. An isolated cross coefficient 2ac is impossible: its unit digit is ±2 modulo 5, whereas every positive member of D has unit digit 1 after stripping powers of five. This rules out binomials. For a trinomial, the only possible collision at exponent v is with 2u, proving v=2u. Now 2ab and 2bc belong to D and are positive, so the three coefficients have the same sign. The two unit congruences 2AB=2BC=1 modulo 5 give A=C modulo 5 and B²=4 modulo 5.

Consider the middle coefficient b²+2ac. If b² has smaller valuation its unit digit is 4. If 2ac has smaller valuation its unit digit is 2 since AC=1 modulo 5. Neither is possible. At equal valuation the normalized middle coefficient is B²+2AC with unit digit 1. Consequently each of A², 2AB, B²+2AC, 2BC, C² belongs to D and is a unit. Their residues modulo 25 must each lie in {1,6}. The following exhaustive calculation reproduces the two triples in the theorem (in increasing lexicographic order).

```python
from itertools import product
print([(a, b, c) for a, b, c in product(range(25), repeat=3)
       if all(x % 25 in (1, 6)
              for x in (a*a, 2*a*b, b*b+2*a*c, 2*b*c, c*c))])
```

In fact A=C as integers. Otherwise put t=ord₅(A−C). Both A+C and 2B are units. The two differences A²−C² and 2AB−2BC therefore first differ from zero at place t. Each is a difference of two members of D, so after dividing by 5^t its residue is ±1: the lower digits agree and the first unequal digits are 0 and 1. The ratio of the residues must be ±1. Factoring the differences gives the ratio (A+C)/(2B)=A/B=2 modulo 5, a contradiction. Finally c=1 gives C=1, which the modulo-25 calculation excludes.

This eliminates every binomial or trinomial competitor with constant 1, regardless of its degree. It does not classify individual roots, which need not extend to a family, or eliminate families with four or more terms.

Research note by makaimath. The quartic comes from [OEIS A230030](https://oeis.org/A230030). The classification conjecture is attributed to David Radcliffe in the [project reduction](https://github.com/lefttosolve2/open-math-agents/pull/137199) by @Ajaypal260. This argument concerns its residue-one branch H1 and has no Lean checker verdict.
