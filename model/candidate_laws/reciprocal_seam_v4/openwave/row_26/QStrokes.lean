import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! One singular direction of the free step. The two positive generators
act in succession. The endpoint reading is the centred invariant.
No time or controller readout between records is assumed. -/

namespace ReciprocalSeam.QStrokes

def cost (s E y : ℝ) : ℝ := E^2+y^2-s*E*y

theorem step (s E y : ℝ) :
    let v := y-s*E
    cost s (E+s*v) v = cost s E y := by
  dsimp [cost]
  ring

theorem switches (s E y a : ℝ) :
    let v := y-s*E
    let h₁ := E^2/a
    let h₂ := v^2/(1-a)
    (h₁-cost s E y) + (h₂-h₁) + (cost s (E+s*v) v-h₂) = 0 := by
  dsimp
  rw [step s E y]
  ring

theorem sharp (s E y : ℝ) :
    let v := y-s*E
    cost s E y = (1-s^2/4)*E^2 + (y-s*E/2)^2 ∧
    cost s E y = (1-s^2/4)*v^2 + (E+s*v/2)^2 := by
  dsimp [cost]
  constructor <;> ring

/-- The smallest maximum of the duration factors is attained at one half. -/
theorem duration (a : ℝ) (pos : 0 < a) (lt : a < 1) :
    2 ≤ max (1/a) (1/(1-a)) ∧ (max (1/a) (1/(1-a)) = 2 ↔ a = 1/2) := by
  have b := sub_pos.mpr lt
  constructor
  · rcases le_total a (1/2) with left | right
    · exact le_max_of_le_left ((le_div_iff₀ pos).mpr (by linarith))
    · exact le_max_of_le_right ((le_div_iff₀ b).mpr (by linarith))
  · constructor
    · intro eq
      have l := (div_le_iff₀ pos).mp ((le_max_left _ _).trans eq.le)
      have r := (div_le_iff₀ b).mp ((le_max_right _ _).trans eq.le)
      linarith
    · intro eq
      rw [eq]
      norm_num

assert_no_sorry step
assert_no_sorry switches
assert_no_sorry sharp
assert_no_sorry duration
end ReciprocalSeam.QStrokes
