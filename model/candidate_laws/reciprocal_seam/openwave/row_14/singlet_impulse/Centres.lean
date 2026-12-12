import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace ReciprocalSeam.SingletImpulse

/-- The colour sites carry +2, the lower sites −2. On a neutral trial, translating
the second moment to c subtracts twice c times the measured dipole. -/
def moment (raw colour lower c : ℝ) := raw - 2*c*(2*colour - 2*lower)

/-- Event by event the colour centroid minimizes the signed second moment
among all centres between the two group means. No fixed mixing weight is needed. -/
theorem centre_bound (raw colour lower c : ℝ)
    (inside : (colour-c)*(c-lower) ≥ 0) :
    moment raw colour lower colour ≤ moment raw colour lower c := by
  unfold moment
  nlinarith [sq_nonneg (colour-c)]

/-- A quadratic term in the impulse only bounds the total first moment.
Any subthreshold part has at most the available norm times the gap. -/
theorem upper_tail (low high threshold mean norm floor ratio : ℝ)
    (hr : ratio ≤ 1) (hfloor : floor ≤ low+high)
    (limit : low ≤ (threshold-mean)*norm)
    (test : (threshold-mean)*norm ≤ (1-ratio)*floor) :
    ratio*(low+high) ≤ high := by
  nlinarith [mul_le_mul_of_nonneg_left hfloor (sub_nonneg.mpr hr)]

/-- Chamber comparison closes the positive cut by extending the balanced
return one link per step, each at three thirds of charge. -/
theorem close_link (neutral charged d : ℝ)
    (raw : neutral - charged < 1/2) (hd : 1 ≤ d) :
    neutral < charged + d*3^2/18 := by
  linarith

end ReciprocalSeam.SingletImpulse
