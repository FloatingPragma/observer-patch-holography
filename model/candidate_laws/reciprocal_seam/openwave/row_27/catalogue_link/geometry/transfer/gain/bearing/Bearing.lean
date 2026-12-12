import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Bearings
set_option autoImplicit false

/-- Outgoing flow on an edge oriented with a positive incidence on the
    first face. The two arguments are the adjacent magnetic readings. -/
noncomputable def flux (h u v x y : ℝ) := h*(u+v)*(x+y)/2

/-- For each incident edge, the change of half the electric square plus
    the share of the face's magnetic product change is minus the outflow. -/
theorem continuity (h x y u v : ℝ) (advance : v = u+h*(x-y)) :
    (v^2-u^2)/2 - h*x*(u+v) = -flux h u v x y := by
  rw [advance]
  unfold flux
  ring

theorem reverse (h x y u v : ℝ) :
    flux h (-u) (-v) y x = -flux h u v x y := by
  unfold flux
  ring

theorem front (x y : ℝ) :
    flux (1/3) 0 ((x-y)/3) x y = (x^2-y^2)/18 := by
  unfold flux
  ring

/-- Three cyclic rim comparisons measure the dot product on zero-sum
    currents. Each rim reads a difference between two neighboring slots. -/
theorem compare (x y z u v w : ℝ) (p : x+y+z=0) :
    (x-y)*(u-v)+(y-z)*(v-w)+(z-x)*(w-u)=3*(x*u+y*v+z*w) := by
  have h := congrArg (fun k : ℝ => k*(u+v+w)) p
  dsimp at h
  linarith

/-- An arbitrary common linear calibration on the two independent slots
    multiplies the area by its own determinant. -/
theorem oriented (a b c d x y u v : ℝ) :
    (a*x+b*y)*(c*u+d*v)-(c*x+d*y)*(a*u+b*v) =
    (a*d-b*c)*(x*v-y*u) := by ring

theorem farther :
    (-4:ℝ)*(-4)+4*3+0*1=28 ∧ 3*((-4:ℝ)*3-4*(-4))=12 ∧
    (4:ℝ)*4+(-1)*0+(-3)*(-4)=28 ∧ 3*((4:ℝ)*0-(-1)*4)=12 := by norm_num

assert_no_sorry continuity
assert_no_sorry reverse
assert_no_sorry front
assert_no_sorry compare
assert_no_sorry oriented
assert_no_sorry farther

end ReciprocalSeam.Bearings
