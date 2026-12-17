import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A common nonnegative source on two concentric rest balls.
The flat and de Sitter weights reduce to max(0,x-y) with different
abscissas and normalizations. No geometry is assigned to a raw reading. -/

namespace V5Common.Nested

noncomputable def term (x y : ℝ) := max 0 (x - y)

theorem cross (x z y : ℝ) (hx : 0 < x) (hz : x < z) (hy : 0 ≤ y) :
    z * term x y ≤ x * term z y := by
  unfold term
  by_cases h : 0 ≤ x - y
  · rw [max_eq_right h, max_eq_right (show 0 ≤ z-y by linarith)]
    nlinarith [mul_nonneg (sub_nonneg.mpr hz.le) hy]
  · rw [max_eq_left (le_of_not_ge h), mul_zero]
    exact mul_nonneg hx.le (le_max_left _ _)

theorem shells {ι : Type*} (I : Finset ι) (x z : ℝ) (r w : ι → ℝ)
    (hx : 0 < x) (hz : x < z) (hr : ∀ i ∈ I, 0 ≤ r i) (hw : ∀ i ∈ I, 0 ≤ w i) :
    z * ∑ i ∈ I, term x (r i) * w i ≤ x * ∑ i ∈ I, term z (r i) * w i := by
  rw [Finset.mul_sum, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [← mul_assoc, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right (cross _ _ _ hx hz (hr i hi)) (hw i hi)

/-- If the fitted readings a,b grow at least in ratio z/x, the measured pair
s,t pay this error even after optimizing over all positive profiles. -/
theorem pair_error (x z a b s t e : ℝ) (hx : 0 ≤ x) (hz : 0 ≤ z)
    (growth : z*a ≤ x*b) (small : |s-a| ≤ e) (large : |t-b| ≤ e) :
    z*s-x*t ≤ (x+z)*e := by
  nlinarith [mul_le_mul_of_nonneg_left (abs_le.mp small).2 hz,
    mul_le_mul_of_nonneg_left (abs_le.mp large).1 hx]

theorem constant_error (a b q e : ℝ) (growth : 32*a ≤ 15*b)
    (small : |q-a| ≤ e) (large : |q-b| ≤ e) : 17/47*q ≤ e := by
  linarith [pair_error 15 32 a b q q e (by norm_num) (by norm_num) growth small large]

/-- A transfer arm with one public completion gains no conditional
entropy on a deterministic refinement, even with the full exterior available. -/
theorem singleton (q extra a b : ℝ) (h : 0 ≤ extra) (inner : a = q)
    (outer : b = q - extra) : b ≤ a := by linarith

theorem no_positive_extension (u v a b : ℝ) (hu : 0 < u) (hv : u < v)
    (ha : 0 < a) (fine : b ≤ a) (growth : v*a ≤ u*b) : False := by
  exact (mul_lt_mul_of_pos_right hv ha).not_ge
    (growth.trans (mul_le_mul_of_nonneg_left fine hu.le))

assert_no_sorry cross
assert_no_sorry shells
assert_no_sorry pair_error
assert_no_sorry constant_error
assert_no_sorry singleton
assert_no_sorry no_positive_extension
end V5Common.Nested
