import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two encodings with identical inside responses. -/
namespace ReciprocalSeam.Pilot
set_option autoImplicit false

/-- On a line of fixed inside input s, the price has a reflection. -/
theorem reflect (s p : ℝ) :
    let q := 5*s/4-p
    6*q^2+10*(s-q)^2 = 6*p^2+10*(s-p)^2 := by
  dsimp
  ring

/-- A station sees a different signed direct response, even though the
contact sees the same four input phases in the two codes. -/
theorem split (u v x y : ℝ) :
    (u+u+v-v)/4 = u/2 ∧ (v+v+u-u)/4 = v/2 ∧
    ((x+x+x+y)-(y+y+y+x))/8 = (x-y)/4 := by
  exact ⟨by ring, by ring, by ring⟩

/-- A single shared reply fixes both station corrections independently
of the receiver's direct polarization. -/
theorem remove (a b r j : ℝ) :
    (a+r*j-a)-(b+r*j-b)=0 := by ring

assert_no_sorry reflect
assert_no_sorry split
assert_no_sorry remove
end ReciprocalSeam.Pilot
