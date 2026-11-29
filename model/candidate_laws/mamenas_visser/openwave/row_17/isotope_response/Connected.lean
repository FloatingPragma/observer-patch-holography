import Mathlib.Tactic
import Mathlib.Data.Real.Sqrt

namespace OPH.MamenasVisser.StationaryStocks

/-- For each triplet, c is its positive generator length in clock units. -/
noncomputable def angle (c s : ℝ) : ℝ := c * s * Real.sqrt (4 + s ^ 2)

theorem seam_curvature {c s : ℝ} (hc : 0 < c) (hs : 0 < s) :
    0 < angle c (2 * s) - 2 * angle c s := by
  have hs2 : 0 < s ^ 2 := sq_pos_of_pos hs
  have hu : 4 + s ^ 2 < 4 + (2*s) ^ 2 := by nlinarith
  have hv := Real.sqrt_lt_sqrt (by positivity : 0 ≤ 4 + s ^ 2) hu
  unfold angle
  nlinarith [mul_pos (mul_pos hc hs) (sub_pos.mpr hv)]

theorem balanced_connected {c₁ c₂ s : ℝ} (h₁ : 0 < c₁) (h₂ : 0 < c₂) (hs : 0 < s) :
    0 < (angle c₁ (2*s) + angle c₂ (2*s)) - 2*(angle c₁ s + angle c₂ s) := by
  linarith [seam_curvature h₁ hs, seam_curvature h₂ hs]

theorem linear_response_cancels (a b s : ℝ) :
    (a*(2*s) + b*(2*s)) - 2*(a*s + b*s) = 0 := by ring

/-- Any sector-affine charge of the equal mixture has the mean of the two mark charges. -/
theorem sector_charge_obstruction {p n blank : ℝ} (h : 2*blank=p+n)
    (hblank : blank=0) (hn : n=0) : p ≠ 1 := by linarith

end OPH.MamenasVisser.StationaryStocks
