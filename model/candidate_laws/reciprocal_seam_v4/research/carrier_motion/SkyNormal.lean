import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Orthogonality and charge controls for the three booked excursions. -/
namespace ReciprocalSeamV4.SkyNormal

theorem phase (e q s a : ℝ) :
    -a*((e+s+q)^2-(e+s)^2) - (-a*((e+q)^2-e^2)) = -2*a*q*s := by
  ring

theorem closure (x y z u v w : ℝ) (h : x+y+z=0) :
    (x+u-v)+(y+v-w)+(z+w-u)=0 := by
  linear_combination h

theorem normal (x y z q c : ℝ)
    (gauss : x+y+z=q) : (x+y+z)/(3*c) = q/(3*c) := by rw [gauss]

/-- An axis expanded in the three material arms is orthogonal to
both field reports only if all its coefficients agree. -/
theorem transverse (x y z r s t a b c : ℝ)
    (zero : x+y+z=0) (zero' : r+s+t=0)
    (u : x*a+y*b+z*c=0) (v : r*a+s*b+t*c=0)
    (hd : x*s-y*r ≠ 0) : a=c ∧ b=c := by
  constructor
  · apply sub_eq_zero.mp
    apply (mul_eq_zero.mp (show (x*s-y*r)*(a-c)=0 by
      linear_combination s*u - y*v - c*s*zero + c*y*zero')).resolve_left hd
  · apply sub_eq_zero.mp
    apply (mul_eq_zero.mp (show (x*s-y*r)*(b-c)=0 by
      linear_combination x*v - r*u - c*x*zero' + c*r*zero)).resolve_left hd

theorem equalDelays (a b c g : ℝ) (h : a=c ∧ b=c) :
    a-g*b-g*c=c-g*a-g*b ∧ b-g*c-g*a=c-g*a-g*b := by
  rw [h.1, h.2]
  exact ⟨rfl,rfl⟩

/-- The largest possible error in a constant fit cannot be below half a write. -/
theorem residual (d e : ℝ) (atZero : -e ≤ d) (atMinus : d+1 ≤ e) :
    1/2 ≤ e := by linarith

assert_no_sorry phase
assert_no_sorry closure
assert_no_sorry normal
assert_no_sorry transverse
assert_no_sorry equalDelays
assert_no_sorry residual
end ReciprocalSeamV4.SkyNormal
