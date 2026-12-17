import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.DepthCheck

/-- Mixed square differences cancel arbitrary one-end offsets. -/
theorem mixed (a b c d u v w z : ℝ) :
    -(((a-c)^2+u+w)-((a-d)^2+u+z)-((b-c)^2+v+w)+((b-d)^2+v+z))/2 =
      (a-b)*(c-d) := by ring

/-- The second contrast annihilates every affine centre. -/
theorem zero_centre (a b c d : ℝ) :
    (a+c)/2 + (b+d)/2 - (a+b)/2 - (c+d)/2 = 0 := by ring

/-- A single invisible coordinate yields a matrix of rank at most one. -/
theorem one_axis (u v x y : ℝ) :
    (u*x)*(v*y)-(u*y)*(v*x)=0 := by ring

/-- Symmetric conversions of the matched first supports instead give full rank. -/
theorem first_support (a b c : ℝ) (h : a < b) (k : b < c) :
    0*((c-b)/4)-((c-b)/2)*((b-a)/4) < 0 := by
  nlinarith [mul_pos (sub_pos.mpr h) (sub_pos.mpr k)]

/-- The gate comparison in arbitrary positive units. -/
theorem predicts (g xx xy yy : ℝ) :
    yy - 2*g*xy + g^2*xx < yy ↔ g*(2*xy-g*xx)>0 := by
  constructor <;> intro h <;> linarith

/-- Varying a hidden scalar gain keeps the endpoint powers fixed. -/
theorem correction (s a b t : ℝ) :
    s + a^2 + b^2 - (1-t)*(a^2+b^2) - t*(2*a*b) = s+t*(a-b)^2 := by ring

assert_no_sorry mixed
assert_no_sorry zero_centre
assert_no_sorry one_axis
assert_no_sorry first_support
assert_no_sorry predicts
assert_no_sorry correction

end ReciprocalSeamV4.DepthCheck
