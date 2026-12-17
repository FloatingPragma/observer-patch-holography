import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailMetric

/-- Independent gains on each transmitted and received slot
    disappear in a comparison of cross products. -/
theorem cancel (x y a b r s t u : ℝ) :
    (r*x*u)*(s*y*t)*(a*b)=(r*a*t)*(s*b*u)*(x*y) := by ring

/-- Face weights are inverse areas. Comparing two normalized
    angular scores selects the side with the smaller face. -/
theorem weight (x y z : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hz : 0 < z) (hlt : y < x) :
    y^2*(x+z) < x^2*(y+z) := by
  have h : 0 < (x-y)*(x*y+z*(x+y)) :=
    mul_pos (sub_pos.mpr hlt) (add_pos (mul_pos hx hy) (mul_pos hz (add_pos hx hy)))
  linarith

/-- A rooted path ending on at most one branch has no product
    involving the two opposite-bank branch directions. -/
theorem unchanged (q x y a b : ℝ) (h : x*y=0) :
    q + 2*x*y*a = q + 2*x*y*b := by
  simp only [mul_assoc 2 x y, h, mul_zero, zero_mul]

/-- The volume square multiplied by 36 is independent of the ambiguous
    bearing between side branches. -/
theorem determinant (c : ℝ) :
    (1-c^2) - c*(c+c^2) + c*(-c^2-c) = (1+c)^2*(1-2*c) := by ring

theorem positive (c : ℝ) (hc : 0 < c) (bound : c < 1/2) :
    0 < (1+c)^2*(1-2*c) :=
  mul_pos (pow_pos (by linarith) _) (by linarith)

assert_no_sorry cancel
assert_no_sorry weight
assert_no_sorry unchanged
assert_no_sorry determinant
assert_no_sorry positive

end ReciprocalSeamV4.RailMetric
