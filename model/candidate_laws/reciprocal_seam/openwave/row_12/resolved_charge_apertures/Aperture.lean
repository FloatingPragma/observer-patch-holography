import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace ReciprocalSeam.ResolvedChargeApertures

/-- A positive cut with weights between zero and one can receive at most the
whole positive charge, in units of a third, for a two-minus-one-minus-one source. -/
theorem cutUpper (positive lower₁ lower₂ : ℝ) (hp : positive ≤ 1)
    (h₁ : 0 ≤ lower₁) (h₂ : 0 ≤ lower₂) :
    2 * positive - lower₁ - lower₂ ≤ 2 := by linarith

/-- The absolute alternating signal, even allowing fractional responses on
every carrier, cannot exceed the total absolute charge of the three carriers. -/
theorem signedMask (positive lower₁ lower₂ : ℝ)
    (hp : |positive| ≤ 1) (h₁ : |lower₁| ≤ 1) (h₂ : |lower₂| ≤ 1) :
    |2 * positive - lower₁ - lower₂| ≤ 4 := by
  rw [abs_le] at *
  constructor <;> linarith [hp.1, hp.2, h₁.1, h₁.2, h₂.1, h₂.2]

end ReciprocalSeam.ResolvedChargeApertures
