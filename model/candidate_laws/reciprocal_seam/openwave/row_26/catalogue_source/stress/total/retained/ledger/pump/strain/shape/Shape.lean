import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Uniqueness of the angular shape after normalizing the first fixed
point to the identity. The weights on a unit test vector are the
nonnegative squared projections in the first moment identity. -/
namespace ReciprocalSeam.AngularShape
set_option autoImplicit false

/-- On a top eigenvector of the relative metric, r is the square
root of the eigenvalue. The ratio of each observed length to its
first-metric length is at most r. -/
theorem upper {ι : Type} [Fintype ι] (a h b : ι → ℝ) (r : ℝ)
    (hr : 0 < r) (hn : ∀ i, 0 ≤ b i)
    (ha : ∑ i, a i = 1) (hb : (∑ i, b i) * r^2 = 1)
    (step : ∀ i, a i = b i * h i) (hi : ∀ i, h i ≤ r) : r ≤ 1 := by
  have h : 1 ≤ (∑ i, b i) * r := by
    rw [← ha, Finset.sum_mul]
    exact Finset.sum_le_sum fun i _ => by
      rw [step]
      exact mul_le_mul_of_nonneg_left (hi i) (hn i)
  have ht := mul_le_mul_of_nonneg_right h hr.le
  rw [pow_two, ← mul_assoc] at hb
  linarith

/-- On the bottom eigenvector all the length ratios are at least r. -/
theorem lower {ι : Type} [Fintype ι] (a h b : ι → ℝ) (r : ℝ)
    (hr : 0 < r) (hn : ∀ i, 0 ≤ b i)
    (ha : ∑ i, a i = 1) (hb : (∑ i, b i) * r^2 = 1)
    (step : ∀ i, a i = b i * h i) (hi : ∀ i, r ≤ h i) : 1 ≤ r := by
  have h : (∑ i, b i) * r ≤ 1 := by
    rw [← ha, Finset.sum_mul]
    exact Finset.sum_le_sum fun i _ => by
      rw [step]
      exact mul_le_mul_of_nonneg_left (hi i) (hn i)
  have ht := mul_le_mul_of_nonneg_right h hr.le
  rw [pow_two, ← mul_assoc] at hb
  linarith

assert_no_sorry upper
assert_no_sorry lower
end ReciprocalSeam.AngularShape
