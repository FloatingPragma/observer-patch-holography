import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.ChargingContrast

/-- A shared nonzero through-rate and positive reverse support let a
forward/reverse ratio recover the activity-corrected cost contrast. -/
theorem corrected_loading_contrast
    (f₀ r₀ f₁ r₁ a₀ a₁ beta c₀ c₁ : ℝ) (hr₀ : r₀ ≠ 0) (hr₁ : r₁ ≠ 0)
    (ha₀ : a₀ ≠ 0) (ha₁ : a₁ ≠ 0) (hb : beta ≠ 0)
    (h₀ : f₀ = r₀ * a₀ * Real.exp (-beta * c₀))
    (h₁ : f₁ = r₁ * a₁ * Real.exp (-beta * c₁)) :
    (Real.log (f₀ / (r₀ * a₀)) - Real.log (f₁ / (r₁ * a₁))) / beta = c₁ - c₀ := by
  have eq₀ : f₀ / (r₀ * a₀) = Real.exp (-beta * c₀) := by
    rw [h₀, mul_comm (r₀ * a₀), mul_div_cancel_right₀ _ (mul_ne_zero hr₀ ha₀)]
  have eq₁ : f₁ / (r₁ * a₁) = Real.exp (-beta * c₁) := by
    rw [h₁, mul_comm (r₁ * a₁), mul_div_cancel_right₀ _ (mul_ne_zero hr₁ ha₁)]
  rw [eq₀, eq₁, Real.log_exp, Real.log_exp]
  apply (div_eq_iff hb).2
  ring

/-- A locally recorded charge gain in a closed inventory requires a
matching loss in the rest of the monitored apparatus. -/
theorem reservoir_charge_reads_relocation
    (sourceBefore sourceAfter receiverBefore receiverAfter background : ℤ)
    (closed : sourceBefore + receiverBefore + background =
      sourceAfter + receiverAfter + background) :
    receiverAfter - receiverBefore = sourceBefore - sourceAfter := by
  omega

/-- The common controller debit cancels from the connected work. -/
theorem controller_contrast (gap c m₀ m₁ : ℝ) :
    (m₁ * gap + c) - (m₀ * gap + c) = (m₁ - m₀) * gap := by
  ring

end OPH.MamenasVisser.ChargingContrast
