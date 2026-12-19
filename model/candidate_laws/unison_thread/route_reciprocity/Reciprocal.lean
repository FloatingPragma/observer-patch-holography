import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra for the finite reciprocal comparison. The source, detector and
common linear transfer calibration are physical assumptions. -/

namespace Thread.RouteReciprocity
open scoped BigOperators

variable {I J E : Type*} [Fintype I]

/-- A projected response of one symmetric kernel passes every weighted test
if the source and receiver are adjoint in the proposed calibration.
E may include arbitrary unobserved degrees of freedom. -/
theorem symmetric_response (w : I → ℝ) (kernel : E → E → ℝ) (drive : J → E)
    (f u : J → I → ℝ)
    (collocated : ∀ j k, ∑ i, w i * (f j i * u k i) = kernel (drive j) (drive k))
    (symm : ∀ x y, kernel x y = kernel y x) (j k : J) :
    ∑ i, w i * (f j i * u k i - f k i * u j i) = 0 := by
  simp_rw [mul_sub]
  rw [Finset.sum_sub_distrib, collocated, collocated, symm (drive j), sub_self]

/-- The later output contains a fresh drive at the intervening step.
h and k here are the symmetric source-response pairings at lags 1 and 2.
This is the weighted sum of the second set of edge coefficients. -/
theorem second_lag (h k : E → E → ℝ) (f g p q : E)
    (h₁ : ∀ x y, h x y = h y x) (h₂ : ∀ x y, k x y = k y x) :
    (k f g + h f q) - (k g f + h g p) - (h q f - h p g) = 0 := by
  rw [h₁ q f, h₁ p g, h₂ g f]
  ring

/-- A signed linear combination on every edge is incompatible with
reciprocity for any nonnegative edge weights of total one. -/
theorem certificate [Fintype J] (w : I → ℝ) (gap : J → I → ℝ) (c : J → ℝ) (a : ℝ)
    (hw : ∀ i, 0 ≤ w i) (total : ∑ i, w i = 1)
    (margin : ∀ i, a ≤ ∑ j, c j * gap j i) :
    a ≤ ∑ j, c j * ∑ i, w i * gap j i := by
  calc
    a = ∑ i, w i * a := by rw [← Finset.sum_mul, total, one_mul]
    _ ≤ ∑ i, w i * ∑ j, c j * gap j i :=
      Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (margin i) (hw i)
    _ = _ := by
      simp_rw [Finset.mul_sum]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ =>
        mul_left_comm _ _ _

assert_no_sorry symmetric_response
assert_no_sorry second_lag
assert_no_sorry certificate
#print axioms certificate
end Thread.RouteReciprocity
