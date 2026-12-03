import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace ReciprocalSeam.RowFour

/-- An idempotent material channel with a left inverse leaves every input unchanged. -/
theorem quiet_identity {α : Type*} (service : α → α)
    (repeats : ∀ ρ, service (service ρ) = service ρ)
    (recoverable : Function.Injective service) (ρ : α) :
    service ρ = ρ :=
  recoverable (repeats ρ)

/-- The three opposite-sign frequencies certify overlap with the prepared singlet.
The joint weak-sector probability includes every out-of-sector read as a failure. -/
theorem singlet_lower_bound (px py pz weak singlet : ℝ)
    (records : px + py + pz = weak + 2 * singlet) (weak_le_one : weak ≤ 1) :
    (px + py + pz - 1) / 2 ≤ singlet := by
  linarith

end ReciprocalSeam.RowFour
