import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace OPH.MamenasVisser.NeutralPartnerFidelity

/-- The diagonal entries of any terminal unitary have norm at most one.
For a diagonal charge-selected branch, the bound is attained by removing
the two phases separately. The squared norm of the branch normalizes
the two intensities. -/
theorem terminal_overlap_bound (a b x y : ℂ)
    (hx : ‖x‖ ≤ 1) (hy : ‖y‖ ≤ 1) :
    ‖a * x + b * y‖ ^ 2 ≤ (‖a‖ + ‖b‖) ^ 2 := by
  have hsum := norm_add_le (a * x) (b * y)
  rw [norm_mul, norm_mul] at hsum
  have ha := mul_le_mul_of_nonneg_left hx (norm_nonneg a)
  have hb := mul_le_mul_of_nonneg_left hy (norm_nonneg b)
  exact (sq_le_sq₀ (norm_nonneg _) (by positivity)).2 (by linarith)

/-- The squared imbalance of the two launch intensities and the squared
maximum interference contrast add to the squared sum of intensities. -/
theorem intensity_visibility (a b : ℝ) :
    (a ^ 2 - b ^ 2) ^ 2 + (2 * a * b) ^ 2 = (a ^ 2 + b ^ 2) ^ 2 := by
  ring

end OPH.MamenasVisser.NeutralPartnerFidelity
