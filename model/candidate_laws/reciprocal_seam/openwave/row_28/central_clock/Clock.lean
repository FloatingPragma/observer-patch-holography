import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite central response comparisons. The interval generator, geodesic
clock identification and calibration of the optical bearings are hypotheses. -/

namespace ReciprocalSeam.CentralClock
set_option autoImplicit false

/-- The same two cuts are used on both probes. This form includes
the flat limit k = 1, with nonzero intercept b. -/
theorem eliminate {x y u v k b q : ℝ}
    (first : u = k*x+b) (second : v = k*y+b)
    (growth : k-1 = q*b) :
    q * (u*y-v*x) = v-u-y+x := by
  rw [first, second]
  linear_combination (x-y)*growth

theorem unique {x y u v k b q : ℝ}
    (first : u = k*x+b) (second : v = k*y+b)
    (growth : k-1 = q*b) (sep : u*y-v*x ≠ 0) :
    q = (v-u-y+x)/(u*y-v*x) :=
  (eq_div_iff sep).2 (eliminate first second growth)

/-- A shift by twice the comparison duration, for the same pulse and
the same aperture. The coefficient of the even part can have either sign. -/
theorem held {m p d s t q : ℝ}
    (zero : d = m-p)
    (one : s = m-p*(1+q))
    (two : t = m-p*(2*(1+q)^2-1)) :
    d-t = (4+2*q)*(d-s) := by
  rw [zero, one, two]
  ring

assert_no_sorry eliminate
assert_no_sorry unique
assert_no_sorry held
end ReciprocalSeam.CentralClock
