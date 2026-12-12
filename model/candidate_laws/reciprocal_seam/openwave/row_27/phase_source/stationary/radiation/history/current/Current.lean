import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The finite multiplier bound for the measured seam and two flux squares.
The triangular symbol and calibrated velocity are supplied hypotheses. -/
namespace ReciprocalSeam.Disk.Current
set_option autoImplicit false

/-- For stiffness l, the factor (1−3v)(1−l/18) multiplies the squared
seam history. Here v denotes the squared group speed. -/
theorem localFlux (l p v : ℝ)
    (lo : 0 < l) (hi : l ≤ 9) (posp : 0 ≤ p) (bound : 1728*p ≤ l^3)
    (speed : 36*l*(1-l/36)*v = 6*l - (3/4)*l^2 + 16*p) :
    1/2 + l*(1-l/9)/48 ≤ (1-3*v)*(1-l/18) ∧
    (1-3*v)*(1-l/18) ≤ 1/2 + l*(1-7*l/108)/48 := by
  have pos : 0 < 12*l*(1-l/36) := mul_pos (by linarith) (by linarith)
  have b : 0 ≤ 1-l/18 := by linarith
  have h : 0 ≤ l^3 := by linarith
  have e :
      12*l*(1-l/36)*((1-3*v)*(1-l/18)) =
      (12*l*(1-l/36)-(6*l-(3/4)*l^2+16*p))*(1-l/18) := by
    linear_combination -(1-l/18)*speed
  constructor
  · apply le_of_mul_le_mul_left _ pos
    linarith only [e, mul_le_mul_of_nonneg_right bound b, mul_le_mul_of_nonneg_right hi h]
  · apply le_of_mul_le_mul_left _ pos
    linarith only [e, mul_nonneg posp b, sq_nonneg (l^2)]

/-- Conversion of the seam contribution to one sixth of the calibrated
clock moment for raw charge q and angle a=q*e/18. -/
theorem clock (e q a : ℝ) (angle : 18*a = q*e) :
    q^2 * (e^2/72) = 18^2*a^2/72 := by
  linear_combination -(q*e+18*a)/72*angle

/-- The triangle fixes one pair product, even without a signed hand. -/
theorem triangle (x y z : ℝ) (sum : x+y+z=0) :
    2*x*y = z^2-x^2-y^2 := by
  linear_combination (x+y-z)*sum

/-- One squared flux separates the remaining choices when both
components meet the chosen face with nonzero divergence. -/
theorem separate (x y : ℝ) (nonzero : x*y ≠ 0) :
    (x+y)^2 ≠ (x-y)^2 := by
  intro same
  apply nonzero
  linear_combination same/4

assert_no_sorry triangle
assert_no_sorry separate
assert_no_sorry localFlux
assert_no_sorry clock
end ReciprocalSeam.Disk.Current
