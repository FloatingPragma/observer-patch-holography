import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! The three energies are total readings on matched, corrected preparations.
No additivity between the stock and its environment is assumed here. -/
namespace ReciprocalSeam.Supplier

/-- A supplied donor is opened early, late or replaced by the independently
priced reference. The same partner remains in the early and reference readings. -/
theorem recover (early late blank gap removal : ℝ)
    (hg : gap = early - late) (hr : removal = late - blank) :
    early - blank = gap + removal := by
  linarith

theorem accuracy (early late blank gap removal e r : ℝ)
    (hg : |gap - (early - late)| ≤ e)
    (hr : |removal - (late - blank)| ≤ r) :
    |gap + removal - (early - blank)| ≤ e + r := by
  rw [abs_le] at hg hr ⊢
  constructor <;> linarith

/-- Stock counts above the common spectators are 2, 2, 1. The observed
order contrast alone cannot distinguish any two single-load energies. -/
theorem shift (early late blank k : ℝ) :
    (early + 2*k) - (late + 2*k) = early - late ∧
    (early + 2*k) - (blank + k) = (early - blank) + k := by
  constructor <;> linarith

/-- Even an independently measured two-copy excess above the blank shifts
twice as much. Additivity residuals alone cannot remove the ambiguity. -/
theorem pairResidual (one two k : ℝ) :
    (two + 2*k) - 2*(one + k) = two - 2*one := by
  linarith

end ReciprocalSeam.Supplier
