import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

namespace OPH.PilotWork

/-- Two probe preparations have opposite one-task contrasts. Any common
source ordering, with possibly different positive gains, incurs an absolute
error of half a task on at least one of the four responses. -/
theorem order_error {a b c d e : ℝ}
    (rank : (a ≤ b ∧ c ≤ d) ∨ (b ≤ a ∧ d ≤ c))
    (a0 : |1-a| ≤ e) (b0 : |0-b| ≤ e)
    (c0 : |0-c| ≤ e) (d0 : |1-d| ≤ e) : 1 ≤ 2*e := by
  rcases rank with ⟨hab, _⟩ | ⟨_, hdc⟩
  · have h₁ := (abs_le.mp a0).2
    have h₂ := (abs_le.mp b0).1
    linarith
  · have h₁ := (abs_le.mp d0).2
    have h₂ := (abs_le.mp c0).1
    linarith

/-- For a mixture with frequency p of pilot 2, the placement contrast in
task payments to 28 vanishes precisely at equal pilot frequencies. -/
theorem mixed_contrast_zero (p : ℝ) : p-(1-p) = 0 ↔ p = 1/2 := by
  constructor <;> intro h <;> linarith

end OPH.PilotWork
