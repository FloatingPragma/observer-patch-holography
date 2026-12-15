import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One radial component suffices for a static spherical release.
All inputs are first variations in matched frames at fixed areal radius r.
The area calibration, vacuum exterior, radial geometry and source readings
are hypotheses. W, V and R denote derivatives with respect to x = 1/q of
the weighted entropy, area loss and balance. Use c = ℏ = L = 1.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/PressureBalance.lean -/

namespace ReciprocalSeam.PressureBalance
open Real

/-- Opposite radial tilts eliminate the mixed component even if it is
unknown. Apply to either the Einstein tensor or the local residuals. -/
theorem radial {s γ nn ne ee plus minus : ℝ} (hs : s ≠ 0)
    (norm : γ^2 = 1 + s^2)
    (hp : plus = γ^2 * nn + 2*γ*s*ne + s^2*ee)
    (hm : minus = γ^2 * nn - 2*γ*s*ne + s^2*ee) :
    (plus + minus - 2*(1+s^2)*nn) / (2*s^2) = ee := by
  apply (div_eq_iff (by positivity : 2*s^2 ≠ 0)).mpr
  rw [hp, hm, norm]
  ring

/-- The static radial component identity in cleared form, using the
initial areal acceleration a on a freely released probe's proper clock. -/
theorem release {r dF a m D g : ℝ} (mass : m = -r*dF/2)
    (acceleration : D = -r^2*a) (component : r^2*g = dF - 2*r*a) :
    D = m + r^3*g/2 := by
  rw [acceleration, mass]
  linear_combination -r/2 * component

/-- Only the combined residual has to vanish. The two readings can
be individually nonzero and can be made on different copies. -/
theorem balance {r η E m D g e W V R : ℝ}
    (source : W = π*E) (area : V = 4*π*m)
    (central : R = W - η*V) (exterior : e = -η*g)
    (radialLaw : D = m + r^3*g/2) :
    R + 2*π*r^3*e = π*(E - 4*η*D) := by
  rw [central, source, area, exterior, radialLaw]
  ring

/-- At any positive radius the single balance is equivalent to the
calibrated inverse-square response to E at that radius. -/
theorem inverse_square {r η E a D e R : ℝ} (hr : 0 < r) (hη : 0 < η)
    (acceleration : D = -r^2*a)
    (measured : R + 2*π*r^3*e = π*(E - 4*η*D)) :
    R + 2*π*r^3*e = 0 ↔ -a = E/(4*η*r^2) := by
  rw [measured, mul_eq_zero, or_iff_right Real.pi_ne_zero, sub_eq_zero,
    acceleration, eq_div_iff (by positivity : 4*η*r^2 ≠ 0)]
  rw [show 4*η*(-r^2*a) = -a*(4*η*r^2) by ring, eq_comm]

/-- Errors of the two signed readings need no independence assumption.
The calibration η, the radius and the source normalization are fixed. -/
theorem uncertainty {r η E a D e R eObs RObs δe δR : ℝ}
    (hr : 0 < r) (hη : 0 < η) (acceleration : D = -r^2*a)
    (measured : R + 2*π*r^3*e = π*(E - 4*η*D))
    (pressureError : |e - eObs| ≤ δe) (centralError : |R - RObs| ≤ δR) :
    |-a - E/(4*η*r^2)| ≤
      (|RObs + 2*π*r^3*eObs| + δR + 2*π*r^3*δe) / (4*π*η*r^2) := by
  let k := 2*π*r^3
  have hk : 0 < k := by unfold k; positivity
  have pos : 0 < 4*π*η*r^2 := by positivity
  have factor : (-a - E/(4*η*r^2)) * (4*π*η*r^2) =
      -((RObs + k*eObs) + (R - RObs) + k*(e - eObs)) := by
    have scale : E/(4*η*r^2) * (4*π*η*r^2) = π*E := by
      rw [show 4*π*η*r^2 = (4*η*r^2)*π by ring, ← mul_assoc,
        div_mul_cancel₀ _ (by positivity : 4*η*r^2 ≠ 0), mul_comm]
    rw [sub_mul, scale]
    rw [acceleration] at measured
    unfold k
    linear_combination measured
  apply (le_div_iff₀ pos).mpr
  rw [← abs_of_pos pos, ← abs_mul, factor, abs_neg]
  apply (abs_add_le _ _).trans
  apply add_le_add
  · exact (abs_add_le _ _).trans (add_le_add le_rfl centralError)
  · rw [abs_mul, abs_of_pos hk]
    exact mul_le_mul_of_nonneg_left pressureError hk.le

end ReciprocalSeam.PressureBalance
