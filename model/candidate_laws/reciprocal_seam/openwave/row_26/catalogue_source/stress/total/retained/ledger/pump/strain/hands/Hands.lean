import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.BridgeTime
set_option autoImplicit false

/-- Swap charge one for zero on a seam. Compare the same swap again
after two units of preload. A linear phase is allowed. -/
theorem subtract (e g a : ℝ) :
    (-g*((e+2-1)^2-(e+2)^2)+a) -
    (-g*((e-1)^2-e^2)+a) = 4*g := by ring

/-- For fixed but different local zeros, two parity stamps on each
preparation remove the two zeros before subtracting the gap. -/
theorem stamps (x y a g : ℝ) :
    ((y+2*(a+3*g))-(y+(a+3*g))) -
    ((x+2*(a-g))-(x+(a-g))) = 4*g := by ring

/-- r is the measured ratio derivative. The fractional phase slope
is the sum of fractional interval and bridge energy slopes. -/
theorem relative (r energy interval bridge : ℝ) :
    3249/5*r + energy*(interval+bridge) =
    (3249/5*r+energy*interval)+energy*bridge := by ring

/-- A pure change of duration cancels, using w = sqrt 5. -/
theorem duration (w angle h : ℝ) (hw : w*w=5) :
    (3249/5)*(-2*(w/3)*angle*h) + (2166*w/5*angle)*h = 0 ∧
    w*(2166*w/5*angle) = 2166*angle := by
  constructor
  · ring
  · calc
      _ = 2166/5*(w*w)*angle := by ring
      _ = _ := by rw [hw]; ring

assert_no_sorry subtract
assert_no_sorry stamps
assert_no_sorry relative
assert_no_sorry duration
end ReciprocalSeam.BridgeTime
