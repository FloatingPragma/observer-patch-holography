import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The sector excesses, the slope formula and the physical area
calibration are supplied independently. The slope is per unit switch
frequency on the specified triple variation. -/

namespace ReciprocalSeam.BlankCapacity

/-- Nonnegative contributions to the measured blank excess give a
two-sided bound on the correction, even without a sector breakdown. -/
theorem slope_bounds {sx sm sa ε h : ℝ}
    (hx : 0 ≤ sx) (hm : 0 ≤ sm) (ha : 0 ≤ sa)
    (total : sx + sm + sa = ε)
    (slope : h = -(9/5) * sx + (9/4) * sm - 18 * sa) :
    -18 * ε ≤ h ∧ h ≤ (9/4) * ε := by
  constructor <;> linarith only [hx, hm, ha, total, slope]

/-- A calibrated gain recovers the sign when the margin is large enough.
At zero excess the measured slope must agree exactly. -/
theorem area_response {η da k h ε : ℝ} (gain : 0 < η)
    (calibration : η * da = k + h)
    (bound : -18 * ε ≤ h ∧ h ≤ (9/4) * ε) :
    (18 * ε < k → 0 < da) ∧ (ε = 0 → η * da = k) := by
  constructor
  · intro margin
    rw [← mul_pos_iff_of_pos_left gain, calibration]
    linarith only [margin, bound.1]
  · intro blank
    linarith only [blank, calibration, bound.1, bound.2]

assert_no_sorry slope_bounds
assert_no_sorry area_response

end ReciprocalSeam.BlankCapacity
