import Std

set_option autoImplicit false

namespace OPH.ReleasedMinority

/-- A resolved output in a mixture of proper independent splits. The lobe
    which could carry the minority has at most two regions. The quantities
    are unnormalized and scaled to a common integer denominator. -/
structure Portion where
  mass : Nat
  ab : Nat
  ac : Nat
  bc : Nat
  split : (ab ≤ mass ∧ ac = 0 ∧ bc = 0) ∨
          (ac ≤ mass ∧ ab = 0 ∧ bc = 0) ∨
          (bc ≤ mass ∧ ab = 0 ∧ ac = 0)

theorem branch (p : Portion) : p.ab+p.ac+p.bc ≤ p.mass := by
  have h := p.split
  omega

/-- Different components may realize different splits. The observed
    quadrature lengths are bounded by the sums via the triangle inequality. -/
theorem mixture (xs : List Portion) (ab ac bc : Nat)
    (hab : ab ≤ (xs.map Portion.ab).sum)
    (hac : ac ≤ (xs.map Portion.ac).sum)
    (hbc : bc ≤ (xs.map Portion.bc).sum) :
    ab + ac + bc ≤ (xs.map Portion.mass).sum := by
  have h : (xs.map Portion.ab).sum + (xs.map Portion.ac).sum +
      (xs.map Portion.bc).sum ≤ (xs.map Portion.mass).sum := by
    clear hab hac hbc
    induction xs with
    | nil => simp
    | cons x xs ih =>
      have hx := branch x
      simp only [List.map_cons, List.sum_cons]
      omega
  omega

/-- Visibility lower bound from two sharp input counts and a square test,
    in fixed integral units. -/
theorem pair_cap (a b v : Nat) (h : v*v ≤ 4*a*b) : v ≤ a+b := by
  have h1 : 4*a*b ≤ (a+b)*(a+b) := by
    by_cases h2 : a ≤ b
    · obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h2
      have h3 : (a+(a+k))*(a+(a+k)) = 4*a*(a+k)+k*k := by grind
      omega
    · obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le (Nat.le_of_not_ge h2)
      have h3 : ((b+k)+b)*((b+k)+b) = 4*(b+k)*b+k*k := by grind
      omega
  by_cases h2 : v ≤ a+b
  · exact h2
  have contra : a+b < v := by omega
  have hh := Nat.mul_self_lt_mul_self contra
  omega

end OPH.ReleasedMinority
