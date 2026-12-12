import Mathlib.Algebra.Group.Hom.Defs
import Mathlib.Algebra.Group.Basic
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Quiet

variable {E B : Type*} [AddCommGroup E] [AddCommGroup B]

/-- The two linear maps can include the time and area calibrations.
    The first gives the change in magnetic reading. -/
def step (turn : E →+ B) (back : B →+ E) (p : E × B) : E × B :=
  let next := p.2 + turn p.1
  (p.1 + back next, next)

def after (turn : E →+ B) (back : B →+ E) (p : E × B) : ℕ → E × B
  | 0 => p
  | n+1 => step turn back (after turn back p n)

/-- An offset with vanishing weighted circulation survives every comparison.
    Every electric increment and every magnetic report coincide. -/
theorem hidden (turn : E →+ B) (back : B →+ E) (e d : E) (b : B)
    (zero : turn d = 0) (n : ℕ) :
    after turn back (e+d,b) n =
      ((after turn back (e,b) n).1+d, (after turn back (e,b) n).2) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [after, after, ih]
    simp only [step, map_add, zero, add_zero]
    rw [add_right_comm _ d]

theorem same_change (turn : E →+ B) (back : B →+ E) (e d : E) (b : B)
    (zero : turn d = 0) (m n : ℕ) :
    (after turn back (e+d,b) n).1 - (after turn back (e+d,b) m).1 =
    (after turn back (e,b) n).1 - (after turn back (e,b) m).1 := by
  rw [hidden turn back e d b zero n, hidden turn back e d b zero m]
  exact add_sub_add_right_eq_sub _ _ _

assert_no_sorry hidden
assert_no_sorry same_change
end ReciprocalSeam.Quiet
