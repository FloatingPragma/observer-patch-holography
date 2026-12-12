import Mathlib.Data.Fintype.Fin
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.OW13.Exchange

/-- The real-valued end of the field argument. For each i a separate
sign flip subtracts twice its contribution from the same relation. -/
theorem separate {n : ℕ} (price : ℝ) (w z : Fin n → ℝ)
    (positive : ∀ i, 0 < w i)
    (initial : price + ∑ i, z i * w i = 0)
    (conjugate : ∀ j, price + (∑ i, z i * w i) - 2 * z j * w j = 0) :
    price = 0 ∧ ∀ i, z i = 0 := by
  have hz (i : Fin n) : z i = 0 := by
    have h : z i * w i = 0 := by linarith [conjugate i]
    exact (mul_eq_zero.mp h).resolve_right (ne_of_gt (positive i))
  exact ⟨by simpa [hz] using initial, hz⟩

/-- A disconnected pooled placement with at most one weak reading
among four sites cannot meet a strict quarter at each one. -/
theorem four (a b c d : ℝ) (h : a+b+c+d ≤ 1)
    (ha : 1/4 < a) (hb : 1/4 < b) (hc : 1/4 < c) : d < 1/4 := by
  linarith

/-- A common work reading imposes one equation on the two local bills. -/
theorem paired (a b both : ℝ) (left : a = 1/18)
    (joint : both = a+b) : both = 0 ↔ b = -1/18 := by
  constructor <;> intro h <;> linarith

assert_no_sorry separate
assert_no_sorry four
assert_no_sorry paired
end ReciprocalSeam.OW13.Exchange
