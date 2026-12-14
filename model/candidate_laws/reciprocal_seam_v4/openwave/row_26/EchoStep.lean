import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra for the radial echo estimate. The profile averaging argument,
observer calibration and physical interpretation remain separate. -/

namespace ReciprocalSeam.EchoEnergy

/-- Bound for a single step with positive weighted excess t. -/
theorem step_bound (r t : ℝ) (hr : 0 ≤ r) (cap : r ≤ 1) (ht : 0 < t) (small : t ≤ 1 / 2) :
    t ^ 2 / ((1 + r + r ^ 2) * (1 - r ^ 3 + t)) ≤ t / 3 := by
  have inner : 0 ≤ (1 + r + r ^ 2) ^ 2 - (2 + r) * t := by
    have h : 0 ≤ 2 + r := by linarith
    nlinarith only [hr, sq_nonneg r, sq_nonneg (r + r ^ 2),
      mul_le_mul_of_nonneg_left small h]
  have den : 3 * t ≤ (1 + r + r ^ 2) * (1 - r ^ 3 + t) := by
    apply sub_nonneg.mp
    rw [show (1 + r + r ^ 2) * (1 - r ^ 3 + t) - 3 * t =
      (1 - r) * ((1 + r + r ^ 2) ^ 2 - (2 + r) * t) by ring]
    exact mul_nonneg (sub_nonneg.mpr cap) inner
  apply (div_le_iff₀ (lt_of_lt_of_le (by linarith only [ht] : 0 < 3 * t) den)).mpr
  nlinarith only [mul_le_mul_of_nonneg_left den ht.le]

/-- Pointwise cost of replacing W by U = W/N. -/
theorem lapse_penalty (N U z : ℝ) (floor : 1 ≤ N) (cap : N ≤ z) (hu : 0 < U)
    (radial : 1 ≤ N * U) :
    U + 1 / U - (N * U + 1 / (N * U)) ≤ (z - 1) ^ 2 / z := by
  have hn : 0 < N := zero_lt_one.trans_le floor
  have hz := hn.trans_le cap
  have lower : 1 / z ≤ N * U / N :=
    (one_div_le_one_div_of_le hn cap).trans (div_le_div_of_nonneg_right radial hn.le)
  have upper : 1 / (N * U) ≤ 1 := div_le_self zero_le_one radial
  have diff : 0 ≤ 1 - 1 / z :=
    sub_nonneg.mpr (div_le_self zero_le_one (floor.trans cap))
  calc
    _ = (N - 1) * (1 / (N * U) - N * U / N) := by field_simp; ring
    _ ≤ (N - 1) * (1 - 1 / z) :=
      mul_le_mul_of_nonneg_left (sub_le_sub upper lower) (sub_nonneg.mpr floor)
    _ ≤ (z - 1) * (1 - 1 / z) := mul_le_mul_of_nonneg_right (sub_le_sub cap le_rfl) diff
    _ = _ := by field_simp

assert_no_sorry step_bound
assert_no_sorry lapse_penalty

end ReciprocalSeam.EchoEnergy
