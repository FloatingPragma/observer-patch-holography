import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.MatchedPort

/-- A matched return along a path weighted p, with phase components c and u.
The complementary address outcomes carry the missing probability. -/
theorem matched_norm (p c u : ℝ) (circle : c^2 + u^2 = 1) :
    (1-p+p*c)^2 + (p*u)^2 = 1-2*p*(1-p)*(1-c) := by
  linear_combination p^2 * circle

/-- An equal physical frequency standard applied to each detector converts a
    held ratio; a common change of chart frequency units cancels. -/
theorem single_scale (standard a b k : ℝ) (hk : k ≠ 0) :
    standard * (k*a)/(k*b) = standard*a/b := by
  by_cases hb : b = 0
  · simp [hb]
  · field_simp

end OPH.MamenasVisser.MatchedPort

