import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite scalar identities on two-dimensional projected terminal records.
u and v denote planar components, h a positive root of a measured variance. -/
namespace ReciprocalSeamV4.MarkDepth

theorem twoArms (a b x : ℝ) :
    ((a-x)^2 + (b-x)^2)/2 = ((a+b)/2-x)^2 + ((b-a)/2)^2 := by ring

theorem middle (a b r s : ℝ) :
    ((a^2+r)+(b^2+s))/2 - ((a+b)/2)^2 =
    (r+s)/2 + ((a-b)/2)^2 := by ring

noncomputable def mass (u v h : ℝ) := (1+u^2+v^2+h^2)/2

theorem norm (u v h : ℝ) :
    (mass u v h)^2 - u^2 - v^2 - (mass u v h-1)^2 = h^2 := by
  unfold mass
  ring

/-- Raw cuts have no third spacelike difference. -/
theorem flatNull (x y u v t s : ℝ) :
    (t-s)^2 - (u-x)^2 - (v-y)^2 - ((t-1)-(s-1))^2 =
    -((u-x)^2+(v-y)^2) := by ring

theorem range (u v h x y k : ℝ) :
    2*(mass u v h * mass x y k -u*x-v*y-(mass u v h-1)*(mass x y k-1)) =
    2*h*k+(u-x)^2+(v-y)^2+(h-k)^2 := by
  unfold mass
  ring

/-- Generalised eigenvalue equation of the measured quadratic forms. -/
theorem pencil (u v h x y k t : ℝ) :
    (u^2+v^2+h^2-t*(x^2+y^2+k^2))*(1-t)-(u-t*x)^2-(v-t*y)^2 =
    h^2-t*(2*h*k+(u-x)^2+(v-y)^2+(h-k)^2)+t^2*k^2 := by ring

/-- The prefactor of each positive eigenvalue is a gain ratio. -/
theorem gain (a b x y : ℝ) (ha : 0 < a) (hb : 0 < b) (hy : 0 < y) :
    (a*x/b)/(a*y/b)=x/y := by field_simp

theorem orientation (x v : ℝ) (hx : x ≠ 0) :
    x^2+(v-1)^2 = x^2+v^2+1-2*(x*v)/x := by
  field_simp
  ring

assert_no_sorry twoArms
assert_no_sorry middle
assert_no_sorry norm
assert_no_sorry flatNull
assert_no_sorry range
assert_no_sorry pencil
assert_no_sorry gain
assert_no_sorry orientation
end ReciprocalSeamV4.MarkDepth
