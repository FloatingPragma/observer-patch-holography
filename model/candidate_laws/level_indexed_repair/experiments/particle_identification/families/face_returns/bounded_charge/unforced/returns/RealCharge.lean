import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace ThreeReturnReadings

/-- A two-site opposite-sign contrast and a three-site same-sign contrast
on closed panels. Each displayed local residue is assigned the same real
increment wherever it is measured, and there are no other increments. -/
theorem only_zero (plus minus : ℝ)
    (pair : plus + minus = 0) (three : minus + minus + minus = 0) :
    plus = 0 ∧ minus = 0 := by
  constructor <;> linarith

/-- Carry independent upper and lower residual bounds from the two panels. -/
theorem bounded (plus minus e₂ e₃ : ℝ)
    (p₁ : -e₂ ≤ plus + minus) (p₂ : plus + minus ≤ e₂)
    (t₁ : -e₃ ≤ minus + minus + minus)
    (t₂ : minus + minus + minus ≤ e₃) :
    (-e₃ / 3 ≤ minus ∧ minus ≤ e₃ / 3) ∧
    (-e₂ - e₃ / 3 ≤ plus ∧ plus ≤ e₂ + e₃ / 3) := by
  constructor <;> constructor <;> linarith

end ThreeReturnReadings
