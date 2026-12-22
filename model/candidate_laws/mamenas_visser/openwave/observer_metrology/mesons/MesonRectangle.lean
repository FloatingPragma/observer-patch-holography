import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.MesonRectangle

/-- Any four additive heavy-light energies, including a common calibration
offset and a change of units, have identically zero mixed difference. -/
theorem additive (c b s d a z : ℝ) :
    ((a*(c+s)+z) - (a*(c+d)+z)) - ((a*(b+s)+z) - (a*(b+d)+z)) = 0 := by ring

/-- A flavour-dependent pair contact is measured by its mixed difference. -/
theorem contact (c b s d kcs kcd kbs kbd : ℝ) :
    ((c+s+kcs) - (c+d+kcd)) - ((b+s+kbs) - (b+d+kbd)) =
      (kcs-kcd) - (kbs-kbd) := by ring

/-- Conversely, the vanishing of all rectangles through one fixed row and
column is sufficient to represent the whole measured spectrum additively. -/
theorem representation {H L : Type*} (h₀ : H) (l₀ : L) (x : H → L → ℝ)
    (hr : ∀ h l, (x h l - x h l₀) - (x h₀ l - x h₀ l₀) = 0) :
    ∃ r : H → ℝ, ∃ s : L → ℝ, ∀ h l, x h l = r h + s l := by
  refine ⟨fun h => x h l₀, fun l => x h₀ l - x h₀ l₀, ?_⟩
  intro h l
  linarith [hr h l]

end OPH.MamenasVisser.MesonRectangle
