import Mathlib.Tactic

namespace OPH.MamenasVisser.ClosedReturnCycle

def connected (w₀₀ w₁₀ w₀₁ w₁₁ : ℝ) : ℝ := w₁₁ - w₁₀ - w₀₁ + w₀₀

def signedCycle (holding forwardCost reverseCost : ℝ) : ℝ :=
  (holding + forwardCost) + (reverseCost - holding)

/-- Every recoverable preparation increment, including stored field energy,
cancels from the complete signed cycle. -/
theorem cycle_operating_cost (holding forwardCost reverseCost : ℝ) :
    signedCycle holding forwardCost reverseCost = forwardCost + reverseCost := by
  unfold signedCycle
  ring

/-- Two ensembles can write different pair work at the held cut and give
identical signed net cycle work, even when the other three lots are fixed. -/
theorem connected_net_cannot_resolve_offset (work₀₀ work₁₀ work₀₁ held cost₁ cost₂ δ : ℝ) :
    connected work₀₀ work₁₀ work₀₁ (signedCycle (held + δ) cost₁ cost₂)
      = connected work₀₀ work₁₀ work₀₁ (signedCycle held cost₁ cost₂) := by
  rw [cycle_operating_cost, cycle_operating_cost]

/-- A recorded forward cut retains the reversible material holding after
deduction of the calibrated electric and operating terms. -/
theorem material_from_forward (holding electric opening : ℝ) :
    holding + electric + opening - opening - electric = holding := by
  ring

/-- An independent signed reverse cut recovers the same holding. -/
theorem material_from_reverse (holding electric reverseCost fixture : ℝ) :
    reverseCost + fixture - (reverseCost + fixture - (holding + electric)) - electric
      = holding := by
  ring

/-- Under independent bounds for the three meters, the propagated interval
covers the material work inferred from that cut. -/
theorem forward_error (gross opening electric material trueOpening trueElectric eg eo ee : ℝ)
    (hg : |gross - (material + trueOpening + trueElectric)| ≤ eg)
    (ho : |opening - trueOpening| ≤ eo) (he : |electric - trueElectric| ≤ ee) :
    |gross - opening - electric - material| ≤ eg + eo + ee := by
  rw [abs_le] at hg ho he ⊢
  constructor <;> linarith [hg.1, hg.2, ho.1, ho.2, he.1, he.2]

/-- Simultaneous bounds for four independent lots cover their connected
contrast, without selecting a zero baseline. -/
theorem connected_error
    (x₀₀ x₁₀ x₀₁ x₁₁ y₀₀ y₁₀ y₀₁ y₁₁ e₀₀ e₁₀ e₀₁ e₁₁ : ℝ)
    (h₀₀ : |x₀₀ - y₀₀| ≤ e₀₀) (h₁₀ : |x₁₀ - y₁₀| ≤ e₁₀)
    (h₀₁ : |x₀₁ - y₀₁| ≤ e₀₁) (h₁₁ : |x₁₁ - y₁₁| ≤ e₁₁) :
    |connected x₀₀ x₁₀ x₀₁ x₁₁ - connected y₀₀ y₁₀ y₀₁ y₁₁|
      ≤ e₀₀ + e₁₀ + e₀₁ + e₁₁ := by
  unfold connected
  rw [abs_le] at h₀₀ h₁₀ h₀₁ h₁₁ ⊢
  constructor <;> linarith [h₀₀.1, h₀₀.2, h₁₀.1, h₁₀.2, h₀₁.1, h₀₁.2, h₁₁.1, h₁₁.2]

end OPH.MamenasVisser.ClosedReturnCycle
