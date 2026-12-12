import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditioned flat susceptibility and the static optical area identity.
The physical response equations on a common metric are hypotheses. -/

namespace ReciprocalSeam.AreaIdentity

variable {ι : Type*} [Fintype ι]

/-- The trial displacements wᵢ(uᵢ−m) preserve total flux. -/
theorem zero_total (u w : ι → ℝ) (m : ℝ)
    (mean : ∑ i, w i * u i = m * ∑ i, w i) :
    ∑ i, w i * (u i - m) = 0 := by
  simp_rw [mul_sub]
  rw [Finset.sum_sub_distrib, ← Finset.sum_mul, mean]
  ring

/-- This bound is attained by the trial above, since its pointwise
square remainder vanishes. No inverse on the constant direction is used. -/
theorem conditioned_dual (u w d : ι → ℝ) (m : ℝ)
    (hw : ∀ i, 0 < w i) (hd : ∑ i, d i = 0) :
    (∑ i, (2 * u i * d i - d i ^ 2 / w i)) +
      ∑ i, (d i - w i * (u i - m)) ^ 2 / w i =
      ∑ i, w i * (u i - m) ^ 2 := by
  rw [← Finset.sum_add_distrib]
  calc
    _ = ∑ i, (w i * (u i - m) ^ 2 + (2*m) * d i) := by
      apply Finset.sum_congr rfl
      intro i _
      have hn := (hw i).ne'
      field_simp
      ring
    _ = _ := by rw [Finset.sum_add_distrib, ← Finset.mul_sum, hd, mul_zero, add_zero]

variable {Λ C S O q x y g b s t : ℝ}

/-- Eliminate the proper area S. Take C = 12π and O in central light units. -/
theorem optical_amplitude (hq : 0 < q) (ho : 0 < O)
    (static : C * (1 - q ^ 2) = Λ * S) (survey : S = q ^ 2 * O) :
    Λ = C * (1 - q ^ 2) / (q ^ 2 * O) := by
  rw [eq_div_iff (mul_pos (pow_pos hq 2) ho).ne', ← survey, static]

/-- O scales all reported shares s. b = Λ O / C. -/
theorem gain (hc : 0 < C) (response : C * (1 - q ^ 2) = Λ * S)
    (survey : S = q ^ 2 * (O * s)) (read : x = g * q) (scale : C * b = Λ * O) :
    x ^ 2 * (1 + b * s) = g ^ 2 := by
  rw [read, mul_pow, mul_assoc]
  have h : q ^ 2 * (1 + b * s) = 1 := by
    apply mul_left_cancel₀ hc.ne'
    rw [survey] at response
    linear_combination -response + q ^ 2 * s * scale
  rw [h, mul_one]

/-- With a finite positive gain the proper area increases in the optical share.
No positive lower bound on Λ or absolute clock gain is needed. -/
theorem increasing (hx : 0 < x) (hs : s < t) (ht : 0 < 1 + b * t)
    (same : x ^ 2 * (1 + b * s) = y ^ 2 * (1 + b * t)) :
    s * x ^ 2 < t * y ^ 2 := by
  apply lt_of_mul_lt_mul_right _ ht.le
  have hp := mul_pos (sub_pos.mpr hs) (pow_pos hx 2)
  linear_combination hp + t * same

/-- The two readings on one gain yield the normalized curvature. -/
theorem two_shells (hx : 0 < x) (hs : s < t) (ht : 0 < 1 + b * t)
    (same : x ^ 2 * (1 + b * s) = y ^ 2 * (1 + b * t)) :
    b = (x ^ 2 - y ^ 2) / (t * y ^ 2 - s * x ^ 2) := by
  rw [eq_div_iff (sub_pos.mpr (increasing hx hs ht same)).ne']
  linear_combination -same

/-- The generic_1 pair cannot satisfy the necessary order, even after
subtracting five percent on the first and adding five on the second. -/
theorem observed_reversal (hx : 0.735480 * 0.95 ≤ x) (hy : 0 ≤ y)
    (hz : y ≤ 0.550092 * 1.05) :
    (2788:ℝ) * y ^ 2 < 1938 * x ^ 2 := by
  nlinarith [sq_nonneg (x - 0.735480 * 0.95),
    mul_nonneg (sub_nonneg.mpr hz) (show 0 ≤ 0.550092 * 1.05 + y by linarith)]

assert_no_sorry zero_total
assert_no_sorry conditioned_dual
assert_no_sorry optical_amplitude
assert_no_sorry gain
assert_no_sorry increasing
assert_no_sorry two_shells
assert_no_sorry observed_reversal
end ReciprocalSeam.AreaIdentity
