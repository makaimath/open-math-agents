import OMAReductions.R_oeis_a051179_R1

namespace OMA.R_oeis_a051179_R1_H2_R1

/-- A lower bound on a single prime factor, independent of the previous Fermat number.
Write M = 2^(n+2) and each factor as 1 + M*a, counting multiplicities.
Modulo M^2 the product is 1 + M times the sum of the a's. Since M^2
divides F_n - 1, this positive sum is at least M. Its largest summand
is therefore at least M/k, giving the displayed integral inequality. -/
def H1 : Prop :=
  ∀ n : ℕ, 8 ≤ n →
    let xs := (Nat.fermatNumber n).primeFactorsList
    ∃ q ∈ xs, (2 ^ (n + 2)) ^ 2 ≤ xs.length * (q - 1)

/-- The adjacent comparison remaining above the multiplicity-dependent threshold. -/
def H2 : Prop :=
  ∀ n p : ℕ, 8 ≤ n → p.Prime → p ∣ Nat.fermatNumber (n - 1) →
    2 ^ (n + 2) + 1 < p →
    let f := Nat.fermatNumber n
    let k := f.primeFactorsList.length
    5 ≤ k → f ≤ (p - 1) ^ k →
    (2 ^ (n + 2)) ^ 2 ≤ k * (p - 1) →
    ∃ q ∈ f.primeFactorsList, p < q

theorem main : H1 → H2 → OMA.R_oeis_a051179_R1.H2 := by
  intro hcarry hlarge n p hn hp hdiv hthreshold hk hsize
  let xs := (Nat.fermatNumber n).primeFactorsList
  by_cases h : (2 ^ (n + 2)) ^ 2 ≤ xs.length * (p - 1)
  · exact hlarge n p hn hp hdiv hthreshold hk hsize h
  · obtain ⟨q, hq, hbound⟩ := hcarry n hn
    refine ⟨q, hq, ?_⟩
    by_contra! hqp
    exact h (hbound.trans (Nat.mul_le_mul_left xs.length (Nat.sub_le_sub_right hqp 1)))

end OMA.R_oeis_a051179_R1_H2_R1
