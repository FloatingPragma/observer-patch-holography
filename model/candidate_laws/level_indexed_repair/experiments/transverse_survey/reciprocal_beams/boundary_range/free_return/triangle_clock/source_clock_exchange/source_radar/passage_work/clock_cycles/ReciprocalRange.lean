import Mathlib.Tactic

namespace OPH.ReciprocalRange

/-- b is the one-way travel-time floor. The earlier excursion sandwiches
    the caller's measured span in one remote interval. The later excursion
    sandwiches the next remote span in the caller's measured interval. -/
theorem eliminate_remote_scale (b earlyCaller lateCaller earlyRemote lateRemote k : ℝ)
    (ratio : 0 ≤ k)
    (earlier : 2*b + earlyCaller ≤ earlyRemote)
    (later : 2*b + lateRemote ≤ lateCaller)
    (withinRemote : k*earlyRemote ≤ lateRemote) :
    2*(1+k)*b ≤ lateCaller-k*earlyCaller := by
  have scaled := mul_le_mul_of_nonneg_left earlier ratio
  nlinarith

/-- Multiplying both remote spans by the same positive lapse preserves this
    comparison of ratios on that observer's own clock. -/
theorem local_ratio (a h k lapse : ℝ) (factor : 0 < lapse) :
    k*(lapse*a) ≤ lapse*h ↔ k*a ≤ h := by
  rw [show k * (lapse * a) = lapse * (k * a) by ring]
  constructor
  · intro hscaled
    by_contra! bad
    have pos := mul_pos factor (sub_pos.mpr bad)
    nlinarith
  · exact fun hlocal => mul_le_mul_of_nonneg_left hlocal factor.le

/-- A gap at the station with the smaller lower clock standard cannot
    contain two regular gaps at the other and a positive round trip if
    its own band has width at most a factor of two. -/
theorem disjoint_failure (b lowOuter lowInner x y z : ℝ)
    (separated : 0 < b) (lowerOrder : lowOuter ≤ lowInner)
    (encloses : 2*b + y + z ≤ x)
    (outerGood : x ≤ 2*lowOuter) (oneGood : lowInner ≤ y) (twoGood : lowInner ≤ z) :
    False := by linarith

end OPH.ReciprocalRange
