import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/-! Source changes from independent to three-quarters agreement have signed
weights (+1,-1,-1,+1)/8 in word order 00,01,10,11. -/

namespace ReciprocalSeam.BoundaryContrast

/-- Every edge is allowed its own arbitrary calibrated reading of its shared
contact word. Equal records in the indicated pairs force zero mixed flux. -/
theorem additive_boundary_contrast {Edge Record : Type*} [Fintype Edge]
    (r00 r01 r10 r11 : Edge → Record) (meter : Edge → Record → ℝ)
    (edgePairs : ∀ e, (r00 e = r01 e ∧ r10 e = r11 e) ∨
                  (r00 e = r10 e ∧ r01 e = r11 e)) :
    (∑ e, meter e (r00 e)) - (∑ e, meter e (r01 e)) -
        (∑ e, meter e (r10 e)) + (∑ e, meter e (r11 e)) = 0 := by
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  apply Finset.sum_eq_zero
  intro e _
  rcases edgePairs e with ⟨h, k⟩ | ⟨h, k⟩ <;> rw [h, k] <;> linarith

/-- The joint-single indicator changes only in word 11. If the connected
ordinary storage and additive boundary work are both zero, another independent
term in the regional budget must supply its positive change. -/
theorem connected_budget (κ ordinary flux extra : ℝ) (h₀ : ordinary = 0)
    (h₁ : flux = 0) (balance : ordinary + κ / 8 = flux + extra) :
    extra = κ / 8 := by linarith

end ReciprocalSeam.BoundaryContrast
