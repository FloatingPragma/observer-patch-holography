import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReturnWork

/-- Hold out two S actions and one T. The affine and general reciprocal
    quadratic coefficients may be different on the two incident panels. -/
theorem doubled_mixed_identity (c l m ss st tt : ℝ) :
    let w := fun (s t : ℝ) => c + l*s + m*t + ss*s^2 + st*s*t + tt*t^2
    w 2 1 = w 2 0 + 2*w 1 1 - 2*w 1 0 - w 0 1 + w 0 0 := by
  dsimp
  ring

/-- The positive parked and incident observations determine the only
    possible calibrations on the four measured numbers of affordable tasks. -/
theorem measured_scale {f₀ f₁ f₂ f₃ : ℝ}
    (park : f₀ - 2*f₁ + f₂ = 0)
    (incident : f₀ - 3*f₁ + 3*f₂ - f₃ = 0) :
    f₂ = f₀ + 2*(f₁-f₀) ∧ f₃ = f₀ + 3*(f₁-f₀) := by
  constructor <;> linarith

theorem no_increasing_passive_scale {f₀ f₁ f₂ f₃ : ℝ}
    (park : f₀ - 2*f₁ + f₂ = 0)
    (incident : f₀ - 3*f₁ + 3*f₂ - f₃ = 0)
    (positiveSelf : 0 ≤ f₁ - 2*f₁ + f₀)
    (ordered : f₀ ≤ f₁) : f₀ = f₁ ∧ f₁ = f₂ ∧ f₂ = f₃ := by
  obtain ⟨_, _⟩ := measured_scale park incident
  constructor
  · linarith
  · constructor <;> linarith

theorem third_difference (c l q : ℝ) :
    let w := fun (s : ℝ) => c + l*s + q*s^2
    w 3 - 3*w 2 + 3*w 1 - w 0 = 0 := by
  dsimp
  ring

theorem no_nonconstant_scale {f₀ f₁ f₂ f₃ : ℝ}
    (park : f₀ - 2*f₁ + f₂ = 0)
    (incident : f₀ - 3*f₁ + 3*f₂ - f₃ = 0)
    (third : f₁ - 3*f₁ + 3*f₁ - f₀ = 0) :
    f₀ = f₁ ∧ f₁ = f₂ ∧ f₂ = f₃ := by
  constructor
  · linarith
  · constructor <;> linarith

end ReturnWork
