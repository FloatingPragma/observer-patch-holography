import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
# Finite inequalities for a polarized comparison

The mixed reading, column normalization, calibration and noise threshold
are inputs. The inequalities do not identify a field, geometry or vacuum.
-/

namespace UnisonLatch.Beam

/-- Cauchy–Schwarz on a finite set of real components. -/
theorem mixed {I : Type*} (s : Finset I) (f r : I → ℝ) :
    (∑ i ∈ s, f i * r i)^2 ≤ (∑ i ∈ s, f i ^ 2) * ∑ i ∈ s, r i ^ 2 :=
  Finset.sum_mul_sq_le_sq_mul_sq s f r

/-- When u vanishes the comparison gives no division by a column norm.
Nonnegativity of h covers that case separately. -/
theorem polarized_bound {C u b d h : ℝ}
    (size : 0 < C) (power : 0 ≤ u) (loss : 0 ≤ h)
    (reading : b = C*u/2) (column : d = 5*C*u/21) (bound : b^2 ≤ h*d) :
    21/20*C*u ≤ h := by
  rcases power.eq_or_lt with zero | pos
  · rw [← zero, mul_zero]
    exact loss
  · rw [reading, column] at bound
    apply le_of_mul_le_mul_right _ (mul_pos size pos)
    linarith

/-- A finite pair of arrays supplies the mixed bound directly. -/
theorem finite_bound {I : Type*} (s : Finset I) (f r : I → ℝ) {C u : ℝ}
    (size : 0 < C) (power : 0 ≤ u)
    (reading : (∑ i ∈ s, f i * r i) = C*u/2)
    (column : (∑ i ∈ s, r i ^ 2) = 5*C*u/21) :
    21/20*C*u ≤ ∑ i ∈ s, f i ^ 2 :=
  polarized_bound size power (Finset.sum_nonneg fun _ _ => sq_nonneg _) reading column
    (mixed s f r)

/-- The supplied scale converts 21/20 to 7/10. -/
theorem calibrated {C u b d h g a P : ℝ}
    (size : 0 < C) (loss : 0 ≤ h) (gain : 0 ≤ g) (power : 0 ≤ P)
    (scale : u = (2/3)*a^2*P) (reading : b = C*u/2)
    (column : d = 5*C*u/21) (bound : b^2 ≤ h*d) :
    7/10*g*C*a^2*P ≤ g*h := by
  have hu : 0 ≤ u := by
    rw [scale]
    exact mul_nonneg (mul_nonneg (by norm_num) (sq_nonneg a)) power
  have result := mul_le_mul_of_nonneg_left
    (polarized_bound size hu loss reading column bound) gain
  rw [scale] at result
  linarith

/-- A separate comparison of the two dimensionless scores. -/
theorem noise_gap {v K P : ℝ} (power : 0 ≤ P) (threshold : 5/3 ≤ v)
    (energy : v*P/6 ≤ K) : P/9 ≤ K - P/6 := by
  linarith [mul_le_mul_of_nonneg_right threshold power]

assert_no_sorry mixed
assert_no_sorry polarized_bound
assert_no_sorry finite_bound
assert_no_sorry calibrated
assert_no_sorry noise_gap

end UnisonLatch.Beam
