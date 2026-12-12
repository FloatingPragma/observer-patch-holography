import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.ReferenceCycle

/-- The operative target price from a separate active clock equals the
whole reading corrected by an evacuation and the two electric costs. -/
theorem close (a d r parking whole extra empty : ℝ)
    (h : whole = a - d - r) (hi : extra = 2*a - d - r)
    (he : empty = d - parking) :
    extra - whole = whole + empty + parking + r ∧ extra - whole = a := by
  constructor <;> linarith

/-- A price retained by the parked stock as well is invisible, including
the changes in local exposure. -/
theorem retained (a d r parking x y z : ℝ) :
    (a+z) - (d+z) - r = a-d-r ∧ (d+z) - (parking+z) = d-parking ∧
    (a+z+x) - (d+z+y) - r = a+x-(d+y)-r := by
  exact ⟨by linarith, by linarith, by linarith⟩

/-- A price multiplying the active clock instead changes a second reading. -/
theorem active (a d r z : ℝ)
    (h : 2*(a+z) - (d+z) - r = 2*a - d - r) : z = 0 := by
  linarith

/-- Charging any share of the two existing return prices to the
positive group preserves the sign of the calibrated comparison. -/
theorem allocation {a r share : ℝ} (positive : 0 < a-r)
    (cost : 0 ≤ r) (cap : share ≤ 1) :
    0 < a - share*r := by
  linarith only [positive,mul_le_mul_of_nonneg_right cap cost]

assert_no_sorry allocation
assert_no_sorry close
assert_no_sorry retained
assert_no_sorry active
end ReciprocalSeam.ReferenceCycle
