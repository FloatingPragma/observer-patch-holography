import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic

/-! Reference-sign certification in a real inner-product space. Complex detector
amplitudes can be realified, preserving norms and the real part of overlaps. -/
namespace OPH.ChargeProfile.Sign
open scoped InnerProductSpace

variable {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- Calibration to a unit reference bounds the hidden real overlap in all
unresolved channels by the two residual powers. -/
theorem residual (r e t : H) (unit : ⟪r,r⟫_ℝ = 1) :
    (⟪e,t⟫_ℝ - ⟪r,e⟫_ℝ * ⟪r,t⟫_ℝ)^2 ≤
    (⟪e,e⟫_ℝ - ⟪r,e⟫_ℝ^2) * (⟪t,t⟫_ℝ - ⟪r,t⟫_ℝ^2) := by
  have h := real_inner_mul_inner_self_le (e - ⟪r,e⟫_ℝ • r) (t - ⟪r,t⟫_ℝ • r)
  simp only [inner_sub_left, inner_sub_right, real_inner_smul_right,
    real_inner_smul_left, unit, real_inner_comm r e, real_inner_comm r t] at h
  linarith only [h]

/-- Strict separation from zero forces the overlap and the calibrated
reference product to have the same nonzero sign. -/
theorem same_sign {z p bound : ℝ} (residual : (z-p)^2 ≤ bound)
    (resolved : bound < p^2) : 0 < z*p := by
  nlinarith [sq_nonneg z]

/-- The two reference-pair norms give a lower bound on the unmeasured third
pair, including at finite resolution. No dimension or phase choice enters. -/
theorem held_pair (r e t : H) :
    2 * ‖r‖ ≤ ‖e+t‖ + ‖r+e‖ + ‖r+t‖ := by
  have id : (2 : ℝ) • r = (r+e) + (r+t) - (e+t) := by module
  calc
    2 * ‖r‖ = ‖(2 : ℝ) • r‖ := by rw [norm_smul]; norm_num
    _ = ‖(r+e) + (r+t) - (e+t)‖ := by rw [id]
    _ ≤ ‖(r+e) + (r+t)‖ + ‖e+t‖ := norm_sub_le _ _
    _ ≤ ‖e+t‖ + ‖r+e‖ + ‖r+t‖ := by linarith [norm_add_le (r+e) (r+t)]

/-- In the exact dark control, the held yield is four times the reference. -/
theorem dark (r e t : H) (re : ‖r+e‖ = 0) (rt : ‖r+t‖ = 0) :
    ‖e+t‖^2 = 4 * ‖r‖^2 := by
  have he : e = -r := eq_neg_of_add_eq_zero_right (norm_eq_zero.mp re)
  have ht : t = -r := eq_neg_of_add_eq_zero_right (norm_eq_zero.mp rt)
  rw [he, ht, ← two_smul ℝ (-r), norm_smul, norm_neg]
  norm_num
  ring

end OPH.ChargeProfile.Sign
