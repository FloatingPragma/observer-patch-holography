import Mathlib

/-! Two distinct stationary stations on one static spherical exterior. The inputs are
the redshift and the reciprocal-ray bearing relations in units of the emitter radius. -/
namespace TwoBeacon

theorem relativeRadius (q z sineA sineB : ℝ) (ha : sineA ≠ 0)
    (angular : q * sineA = z * sineB) : q = z * sineB / sineA :=
  (eq_div_iff ha).2 angular

theorem compactness (u q z : ℝ) (resolved : 1 - q*z^2 ≠ 0)
    (lapse : z^2 * (1 - 2*q*u) = 1 - 2*u) :
    u = (1-z^2)/(2*(1-q*z^2)) := by
  apply (eq_div_iff (mul_ne_zero (by norm_num) resolved)).2
  linarith only [lapse]

theorem clockOriginCancellation (a₀ a₁ b₀ b₁ z originA originB : ℝ) :
    (a₁+originA)-(a₀+originA) + z*((b₁+originB)-(b₀+originB)) =
    a₁-a₀ + z*(b₁-b₀) := by ring

end TwoBeacon
