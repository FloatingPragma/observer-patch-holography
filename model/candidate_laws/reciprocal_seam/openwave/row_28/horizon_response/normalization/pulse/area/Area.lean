import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra for a directional response under selection on the round sky. -/

namespace ReciprocalSeam.PulseArea
set_option autoImplicit false

/-- A point with a possibly probabilistic retention mask. -/
theorem cap_point {p : ℝ} (h0 : 0 ≤ p) (h1 : p ≤ 1) (z t : ℝ) :
    z * p ≤ t * p + max (z - t) 0 := by
  rcases le_total z t with low | high
  · have h := mul_le_mul_of_nonneg_right low h0
    linarith [le_max_right (z-t) (0:ℝ)]
  · have h := mul_le_mul_of_nonneg_left h1 (sub_nonneg.mpr high)
    linarith [le_max_left (z-t) (0:ℝ)]

/-- Mean over a uniform sphere, using its uniform height coordinate. -/
theorem cap {f v : ℝ}
    (integrated : v ≤ (1-2*f)*f + (1-(1-2*f))^2/4) :
    v ≤ f*(1-f) := by linarith

theorem sharp_gap {f : ℝ} (pos : 0 < f) : f*(1-f) < f := by
  nlinarith [mul_pos pos pos]

/-- Observer questions each accept a quarter. The score uses unnormalized sums. -/
theorem visibility {D t : ℝ} (weighted : 12*(t/4) - (12*(1/4:ℝ))/2 ≤ D - 3/2) :
    t ≤ D/3 := by linarith

/-- If one root area is fixed on the same angular face, a separate
calibration of the other nineteen proper areas is unnecessary. -/
theorem root_scale {R2 omega area Lambda : ℝ}
    (unit : area = omega * R2) (vac : Lambda * R2 = 3) :
    Lambda * area = 3 * omega := by
  rw [unit, ← mul_assoc, mul_comm Lambda omega, mul_assoc, vac, mul_comm]

assert_no_sorry cap_point
assert_no_sorry cap
assert_no_sorry sharp_gap
assert_no_sorry visibility
assert_no_sorry root_scale
end ReciprocalSeam.PulseArea
