import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

namespace ReciprocalSeam.EndpointExchange
open Real

/-- After the one-bit weak-reference threshold and first-lobe weak calibration, the
lower-weak phase probability alone determines the relative colour charge. -/
theorem colour_from_lower_fringe (x : ℝ) (hlo : -1 ≤ x) (hhi : x ≤ 1)
    (lower : (1 - cos ((x + 1) * (π / 2))) / 2 = 3 / 4) : x = 1/3 := by
  have h₁ : 0 ≤ (x+1)*(π/2) := mul_nonneg (by linarith) (by positivity)
  have h₂ : (x+1)*(π/2) ≤ π := by
    nlinarith [mul_nonneg (show 0 ≤ 1-x by linarith) pi_pos.le]
  have hangle : (x+1)*(π/2) = π - π/3 := by
    apply Real.injOn_cos ⟨h₁,h₂⟩ ⟨by linarith [pi_pos],by linarith [pi_pos]⟩
    rw [Real.cos_pi_sub, Real.cos_pi_div_three]
    linarith
  have hprod : (x-1/3)*π = 0 := by nlinarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp hprod).resolve_right (ne_of_gt pi_pos))

end ReciprocalSeam.EndpointExchange
