import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Two calibrated launch terms in an echo comparison. -/

namespace Proofs.Shift

theorem local_colour (s x y z : ℝ) (total : x+y+z=1) :
    s*x/2+s*y/2=s*(1-z)/2 := by
  rw [show 1-z=x+y by linarith]
  ring

theorem work_contrast (price c u v : ℝ) :
    price*(1-c*(1-v))-price*(1-c*(1-u))=price*c*(v-u) := by ring

/-- Signs above are unrelated to clock calibration. -/
theorem zero (a b p : ℝ) (h : (b-a)*p= -a) :
    (1-p)*a+p*b=0 := by linarith

theorem inverse (a b c d u p : ℝ) :
    d*(a*u+b*p)-b*(c*u+d*p)=(a*d-b*c)*u ∧
    a*(c*u+d*p)-c*(a*u+b*p)=(a*d-b*c)*p := by
  constructor <;> ring

/-- If joint transfer and masked transfer measured one common positive delay
on two local clocks up to constant rates, their ratios would agree. -/
theorem different_ratios (x y : ℝ) (hx : 0<x)
    (joint : 4*x=4*y) (masked : 5*x=4*y) : False := by linarith

assert_no_sorry local_colour
assert_no_sorry work_contrast
assert_no_sorry zero
assert_no_sorry inverse
assert_no_sorry different_ratios

end Proofs.Shift
