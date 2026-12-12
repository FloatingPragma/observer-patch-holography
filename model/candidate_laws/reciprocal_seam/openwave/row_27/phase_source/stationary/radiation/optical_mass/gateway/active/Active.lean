import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Scalar identities after cancelling the common terminal splitter.
x,y and u,v are the two cosine/sine pairs. The standing wave profile,
the phase commutator and the contact implementation are separate. -/
namespace ReciprocalSeam.Gateway.Active
set_option autoImplicit false

noncomputable def realPart (c s x y u v : ℝ) :=
  ((c-s*y)*(c-s*v) + (s*x)*(s*u) + (c+s*y)*(c+s*v) + (s*x)*(s*u))/2

noncomputable def imagPart (c s x y u v : ℝ) :=
  ((c-s*y)*(s*u) - (s*x)*(c-s*v) + (c+s*y)*(s*u) - (s*x)*(c+s*v))/2

theorem exits (c s x y u v : ℝ) :
    realPart c s x y u v = c^2 + s^2*(x*u+y*v) ∧
    imagPart c s x y u v = c*s*(u-x) := by
  unfold realPart imagPart
  constructor <;> ring

theorem twoColours (c s x y u v : ℝ) :
    realPart s c x y u v - realPart c s x y u v = (s^2-c^2)*(1-(x*u+y*v)) ∧
    imagPart s c x y u v = imagPart c s x y u v := by
  unfold realPart imagPart
  constructor <;> ring

theorem second (c s w x y : ℝ) (unit : x^2+y^2=1) :
    realPart 0 (w*c) (-y) x (-y) x - realPart 0 (w*s) (-y) x (-y) x =
    -(s^2-c^2)*w^2 := by
  rw [(exits ..).1, (exits ..).1, show (-y)*(-y)+x*x=1 by nlinarith]
  ring

theorem sign (c s x y u v X : ℝ) (hand : c^2 ≤ s^2) (centred : 0 ≤ X)
    (unit : x^2+y^2=1) (other : u^2+v^2=1) :
    0 ≤ X*(realPart s c x y u v - realPart c s x y u v) := by
  rw [(twoColours ..).1]
  exact mul_nonneg centred (mul_nonneg (sub_nonneg.mpr hand)
    (by nlinarith [sq_nonneg (x-u),sq_nonneg (y-v)]))

assert_no_sorry exits
assert_no_sorry twoColours
assert_no_sorry second
assert_no_sorry sign
end ReciprocalSeam.Gateway.Active
