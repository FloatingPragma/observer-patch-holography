import Mathlib.Tactic

open scoped BigOperators

namespace OPH.MamenasVisser.WorkHistory

/-- At a resolved local battery debit, the outgoing rung fixes the
incoming one. Two different initial rungs cannot contribute to that bin. -/
theorem incoming_rung_unique (i j final debit : ℤ)
    (hi : final - i = debit) (hj : final - j = debit) : i = j := by
  omega

/-- The two endpoint meter identities close the common debit without
identifying either individual work record. -/
theorem sum_debits (b₀ b₁ c₀ c₁ i j m n : ℝ)
    (left : b₀+i=b₁+m) (right : c₀+j=c₁+n) :
    (b₀-b₁)+(c₀-c₁) = (m+n)-(i+j) := by
  linarith

/-- After a copied work read and inverse drive, both batteries can be
ready. The phase deficit on that cohort is the squared difference of the
two calibrated work laws divided by their ready normalization. -/
theorem work_overlap {R : Type} [Fintype R] (p q : R → ℝ)
    (h : (∑ r : R, ((p r)^2 + (q r)^2)) ≠ 0) :
    1 - (2 * (∑ r : R, p r * q r)) / (∑ r : R, ((p r)^2 + (q r)^2)) =
      (∑ r : R, (p r - q r)^2) / (∑ r : R, ((p r)^2 + (q r)^2)) := by
  field_simp
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro r _
  ring

theorem disjoint_history_gives_zero {R : Type} [Fintype R] (p q : R → ℝ)
    (h : ∀ r : R, p r * q r = 0) : (∑ r : R, p r * q r) = 0 := by
  simp only [h, Finset.sum_const_zero]

end OPH.MamenasVisser.WorkHistory
