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

/-- One dark pair and one nearly maximally bright pair force a dark
held pair. This uses only powers of equally normalized single and paired
pulses. No law for the phase advance or detector dimension enters. -/
theorem bright_dark (r e t : H) :
    ‖e+t‖^2 ≤ 2 * (‖r+e‖^2 + 2*‖r‖^2 + 2*‖t‖^2 - ‖r+t‖^2) := by
  have decomp : e+t = (r+e) + (t-r) := by abel
  have nonneg := sq_nonneg (‖(r+e) - (t-r)‖)
  rw [norm_sub_sq_real] at nonneg
  have h : ‖e+t‖^2 ≤ 2*(‖r+e‖^2 + ‖t-r‖^2) := by
    rw [decomp, norm_add_sq_real]
    linarith
  have para : ‖t-r‖^2 + ‖r+t‖^2 = 2*‖r‖^2 + 2*‖t‖^2 := by
    rw [norm_sub_sq_real, norm_add_sq_real, real_inner_comm t r]
    ring
  linarith

theorem held_sign (r e t : H) (single_r : ‖r‖^2 ≤ 101/100)
    (single_t : ‖t‖^2 ≤ 101/100) (near_dark : ‖r+e‖^2 ≤ 6/100)
    (near_bright : 399/100 < ‖r+t‖^2)
    (single_e_lo : 99/100 < ‖e‖^2) (single_t_lo : 99/100 < ‖t‖^2) :
    ‖e+t‖^2 < 22/100 ∧ ⟪e,t⟫_ℝ < -88/100 := by
  have held := bright_dark r e t
  have bound : ‖e+t‖^2 < 22/100 := by linarith
  exact ⟨bound, by linarith only [bound, single_e_lo, single_t_lo, norm_add_sq_real e t]⟩

/-- r,e,t here include a common coherent blank b. A lower bound L on
the bright-pair norm minus the blank norm bounds the still-unmeasured
pair, without choosing any phase for the background. -/
theorem affine_forecast (b r e t : H) {L : ℝ} (hL : 0 ≤ L)
    (bright : L + ‖b‖ ≤ ‖r+t-b‖) :
    ‖e+t-b‖ ≤ ‖r+e-b‖ + ‖t-r‖ ∧
    ‖t-r‖^2 ≤ 2*‖r‖^2 + 2*‖t‖^2 - L^2 := by
  have size : L ≤ ‖r+t‖ := by linarith [norm_sub_le (r+t) b]
  have square : L^2 ≤ ‖r+t‖^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr size) (show 0 ≤ ‖r+t‖+L by positivity)]
  constructor
  · have eq : e+t-b = (r+e-b)+(t-r) := by abel
    rw [eq]
    exact norm_add_le _ _
  · rw [norm_sub_sq_real, real_inner_comm r t]
    rw [norm_add_sq_real] at square
    linarith

/-- Once the held setting is read, alternating the four shutter powers
removes a common coherent background exactly. Here e,t are the actual
pulse responses above that background. -/
theorem four_shutters (b e t : H) :
    ‖b+e+t‖^2 - ‖b+e‖^2 - ‖b+t‖^2 + ‖b‖^2 = 2*⟪e,t⟫_ℝ := by
  simp only [norm_add_sq_real, inner_add_left]
  ring

end OPH.ChargeProfile.Sign
