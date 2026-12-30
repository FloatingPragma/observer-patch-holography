import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.ForkEcho

/-- B precedes F40, C follows F129 and K129, and F11 precedes K12.
All dates use O's local K intervals on this one preparation. -/
theorem wait_at_occupied (b c f11 f40 f129 f : ℝ)
    (before : b < f40) (afterPilot : f129 < c) (afterLocal : 129 < c)
    (calibration : f11 < 12) (early : f40 - f11 = 29 * f)
    (late : f129 - f40 = 89 * f) :
    10413 / 118 < c - b := by
  linarith only [before, afterPilot, afterLocal, calibration, early, late]

/-- Only the ratio of the earlier mean period to the later mean matters. -/
theorem drift_bound (w early late R : ℝ)
    (linearPart : 89 * late < w) (earlierPart : 117 - 29 * early < w)
    (drift : early ≤ R * late) (nonnegative : 0 ≤ R) :
    10413 < (89 + 29 * R) * w := by
  have rescaled := mul_le_mul_of_nonneg_left (le_of_lt linearPart) nonnegative
  nlinarith only [earlierPart, drift, rescaled]

/-- Total occupied journey below 91 periods, and whole vacant echo below 3. -/
theorem late_excess (occupiedWait vacantWait occupiedTravel : ℝ)
    (wait : 10413 / 118 < occupiedWait) (blank : vacantWait < 3)
    (total : occupiedWait + occupiedTravel < 91) :
    10059 / 118 < occupiedWait - vacantWait ∧ occupiedTravel < 325 / 118 := by
  constructor <;> linarith

assert_no_sorry wait_at_occupied
assert_no_sorry drift_bound
assert_no_sorry late_excess
end OPH.ForkEcho
