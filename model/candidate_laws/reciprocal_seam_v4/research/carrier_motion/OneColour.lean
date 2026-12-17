import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One colour on the seven-holder release. The transition frequencies
are inputs from the integer comparison, with one fixed launch distribution
across stopping counts. Use differences of two candidate weight lists to
express uniqueness. The two teams have no observer in common. -/
namespace ReciprocalSeamV4.OneColour

/-- Normalization together with B1, D1, B2, B3, D3 and B5. -/
theorem bd (a b c d e f g : ℝ)
    (mass : a+b+c+d+e+f+g=0)
    (b1 : b+c=0) (d1 : d=0) (b2 : b+c+2*f=0)
    (b3 : 4*a+b+c+2*f=0) (d3 : b+c+2*d+4*e=0)
    (b5 : 4*a+b+5*c+4*d+2*f=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 ∧ e=0 ∧ f=0 ∧ g=0 := by
  refine ⟨?_,?_,?_,d1,?_,?_,?_⟩
  all_goals linarith

/-- Normalization together with A1, C1, E1, C2, A3 and C5. -/
theorem ace (a b c d e f g : ℝ)
    (mass : a+b+c+d+e+f+g=0)
    (a1 : a=0) (c1 : b+c=0) (e1 : e=0)
    (c2 : b+c+2*d=0) (a3 : 4*a+b+c+2*f=0)
    (c5 : 4*a+5*b+c+4*d+2*f=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 ∧ e=0 ∧ f=0 ∧ g=0 := by
  refine ⟨a1,?_,?_,?_,e1,?_,?_⟩
  all_goals linarith

set_option maxHeartbeats 2000000 in
/-- Equal mean positions at write five and equal mean velocities over
the next two writes imply the same launch weights. The row multipliers
in the calibrated axes are 16,16,8,128,128,128. -/
theorem kinematics (a b c d e f g : ℝ)
    (mass : a+b+c+d+e+f+g=0)
    (x : 4*a+17*b+21*c+12*d+16*e+26*f+32*g=0)
    (y : -20*a-3*b-7*c+8*d+24*e-18*f+16*g=0)
    (z : 2*a+b+3*c+3*d+2*e+f+4*g=0)
    (vx : 32*a-15*b+21*c+22*d+4*e-40*f-24*g=0)
    (vy : 24*a+33*b+5*c-22*d-20*e-12*f-8*g=0)
    (vz : 8*a+27*b-9*c-2*d+4*e-4*f-24*g=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 ∧ e=0 ∧ f=0 ∧ g=0 := by
  refine ⟨?_,?_,?_,?_,?_,?_,?_⟩
  all_goals linarith

/-- Changes from 43 launches per holder. At each signed coordinate
unit the seven counts are nonnegative. The same holds on their convex hull.
Only the last three rows of the measured response change. -/
theorem axes (r s t : ℝ) :
    let a := -12*r+24*s-15*t
    let b := -5*r-s+14*t
    let c := 43*r-s+2*t
    let d := -13*r-41*s+22*t
    let e := 15*r+15*s-15*t
    let f := -7*r-11*s-2*t
    let g := -21*r+15*s-6*t
    a+b+c+d+e+f+g=0 ∧
    4*a+17*b+21*c+12*d+16*e+26*f+32*g=0 ∧
    -20*a-3*b-7*c+8*d+24*e-18*f+16*g=0 ∧
    2*a+b+3*c+3*d+2*e+f+4*g=0 ∧
    32*a-15*b+21*c+22*d+4*e-40*f-24*g=1152*r ∧
    24*a+33*b+5*c-22*d-20*e-12*f-8*g=1152*s ∧
    8*a+27*b-9*c-2*d+4*e-4*f-24*g=288*t := by
  dsimp
  refine ⟨?_,?_,?_,?_,?_,?_,?_⟩
  all_goals ring

/-- Applied to each axis, transporting the two endpoint means by
the measured origin shift and reversal reverses the mean velocity. -/
theorem changeOfFrame (p q offset : ℝ) :
    ((offset-q)-(offset-p))/2 = -((q-p)/2) := by ring

/-- For both teams the measured Gram of the three arms at B has
positive determinant when the common dot product is -c. -/
theorem threeArms (c : ℝ) (lo : 0<c) (hi : 2*c<1) :
    0 < 1-3*c^2-2*c^3 := by
  have pos : 0<1+c := by linarith
  have gap : 0<1-2*c := by linarith
  rw [show 1-3*c^2-2*c^3=(1+c)*(1+c)*(1-2*c) by ring]
  exact mul_pos (mul_pos pos pos) gap

assert_no_sorry bd
assert_no_sorry ace
assert_no_sorry kinematics
assert_no_sorry axes
assert_no_sorry changeOfFrame
assert_no_sorry threeArms
end ReciprocalSeamV4.OneColour
