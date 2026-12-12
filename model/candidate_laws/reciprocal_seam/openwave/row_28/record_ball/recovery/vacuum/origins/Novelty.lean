import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Novelty

open Finset

/-- If every class occurs at least r times as often, so does any
nonnegative additive reading. -/
theorem domination {n : ℕ} (a b w : Fin n → ℝ) (r : ℝ)
    (counts : ∀ i, r * a i ≤ b i) (positive : ∀ i, 0 ≤ w i) :
    r * (∑ i, a i * w i) ≤ ∑ i, b i * w i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (counts i) (positive i)

/-- Relative tolerance of two putatively equal readings, in units of
the target increment. -/
theorem lower_error (x y r e : ℝ) (pos : 0 ≤ r)
    (ratio : r * x ≤ y) (first : 1-e ≤ x) (last : y ≤ 1+e) :
    r - 1 ≤ (r + 1) * e := by
  nlinarith [mul_le_mul_of_nonneg_left first pos]

assert_no_sorry domination
assert_no_sorry lower_error

end ReciprocalSeam.Novelty
