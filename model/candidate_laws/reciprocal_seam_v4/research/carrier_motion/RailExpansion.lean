import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailExpansion

/-- An echo taking optical length d has a fractional linear return map. -/
theorem drop (x y c d : ℝ)
    (h : x-y=d*(1+c*x)*(1+c*y)) :
    (1+c*d*(1+c*x))*y=x-d*(1+c*x) := by
  linear_combination -h

/-- Clearing denominators of the lower bound on the ratio of drops. -/
theorem envelope (x c d : ℝ) :
    (1+c*d*(1+c*x))*(1+x*((1+c)^2-1)) -
      (1+c*x)^2*(1+c*d*(1+c)) =
      c^2*(1-x)*(x-d*(1+c*x)) := by ring

theorem bound (x c d r : ℝ) (hc : 0 ≤ c) (hd : 0 < d)
    (hx : 0 < x) (h1 : x < 1) (h : d*(1+c*x) < x)
    (e : r*(1+c*x)^2*(1+c*d*(1+c))=(1+c)^2*(1+c*d*(1+c*x))) :
    (1-x*r)*((1+c)^2-1) ≤ r-1 := by
  have p : 0 < (1+c*x)^2*(1+c*d*(1+c)) := by positivity
  apply le_of_mul_le_mul_right _ p
  have z : 0 ≤ (1+c)^2*(c^2*(1-x)*(x-d*(1+c*x))) := by
    have a := sub_pos.mpr h1
    have b := sub_pos.mpr h
    positivity
  rw [← envelope x c d] at z
  linear_combination z - (1+x*((1+c)^2-1))*e

/-- An equal-drop test leaves no finite-interval correction. -/
theorem rigid (x c : ℝ) (hc : 0 ≤ c) (hx : x < 1)
    (b : (1-x)*((1+c)^2-1) ≤ 0) : c=0 := by
  by_contra h
  have q : 0 < (1+c)^2-1 := by nlinarith [lt_of_le_of_ne hc (Ne.symm h)]
  exact (not_lt.mpr b) (mul_pos (sub_pos.mpr hx) q)

/-- The first two candidate pairings fix the common exponential factor. -/
theorem calibrate (r : ℝ) (hr : r<1) (h : 1-r=r^2-r^4) :
    r^3+r^2=1 := by
  apply mul_left_cancel₀ (ne_of_gt (sub_pos.mpr hr))
  linear_combination -h

theorem first_held (r : ℝ) (h : r^3+r^2=1) : r^3-r^6=1-r := by
  linear_combination (-r^3+r^2-r+1)*h

theorem second_held (r : ℝ) (h : r^3+r^2=1) : r^4-r^9=1-r := by
  linear_combination (-r^6+r^5-r^4+r^2-r+1)*h

/-- Constant end lags preserve collinearity in the exponential variable. -/
theorem secants (x y z a b : ℝ) :
    ((a*x-b)-(a*y-b))*(y-z)=((a*y-b)-(a*z-b))*(x-y) := by ring

assert_no_sorry drop
assert_no_sorry envelope
assert_no_sorry bound
assert_no_sorry rigid
assert_no_sorry calibrate
assert_no_sorry first_held
assert_no_sorry second_held
assert_no_sorry secants

end ReciprocalSeamV4.RailExpansion
