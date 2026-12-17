import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.SeamLaps

/-- The two traversals of an interior contact in an endpoint transposition.
The interior stock carries charge c and is restored. -/
theorem link (e a c b : ℝ) : e + (c-a) + (b-c) = e + (b-a) := by ring

noncomputable def second (y u v : ℝ) :=
   ((y+u)^2+(y-u)^2-(y+v)^2-(y-v)^2)/2

theorem pair (y u v : ℝ) :
    ((y+u+v)^2 - (y+u-v)^2 - (y-u+v)^2 + (y-u-v)^2)/8 = u*v := by ring

def fourth (y u v : ℝ) :=
   ((y+u+v)^4-(y+u-v)^4-(y-u+v)^4+(y-u-v)^4)

noncomputable def signedFourth (y u v : ℝ) :=
   (fourth y (2*u) v - fourth y u (2*v))/96

theorem cancel (y u v : ℝ) :
    second y u v = u^2-v^2 ∧ second y u (-v) = u^2-v^2 ∧
    signedFourth y u v = u*v*(u^2-v^2) ∧
    signedFourth y u (-v) = -(u*v*(u^2-v^2)) := by
  unfold second signedFourth fourth
  refine ⟨?_,?_,?_,?_⟩ <;> ring

theorem decode (p ref : ℝ) (h : ref ≠ 0) :
    (1 - ((1-p)*ref + p*(-ref))/ref)/2 = p := by
  field_simp
  ring

theorem hidden (p q : ℝ) :
    (1-p)*q+p*q=q := by ring

/-- Same occupied mark controls all the prepared patches in one shot. -/
theorem common (p z : ℝ) :
    ((1-p)*z^2 + p*(-z)^2) - ((1-p)*z+p*(-z))^2 =
    4*p*(1-p)*z^2 := by ring

theorem barycentre (p t h : ℝ) :
    (1-p)*(t/2)+p*(-t/2) = (1-2*p)*t/2 ∧
    h*(1-p)=h*(1/2 + (1-2*p)/2) := by constructor <;> ring

assert_no_sorry link
assert_no_sorry pair
assert_no_sorry cancel
assert_no_sorry decode
assert_no_sorry hidden
assert_no_sorry common
assert_no_sorry barycentre

end ReciprocalSeamV4.SeamLaps
