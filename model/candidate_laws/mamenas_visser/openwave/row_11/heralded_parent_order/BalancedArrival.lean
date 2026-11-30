import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.BalancedArrival

/-- Equal departure and arrival sums cancel the diagonal and equate the three signed differences. -/
theorem balanced_differences (p01 p02 p10 p12 p20 p21 : ℝ)
    (h0 : p01 + p02 = p10 + p20) (h1 : p10 + p12 = p01 + p21) :
    p01 - p10 = p12 - p21 ∧ p12 - p21 = p20 - p02 := by
  constructor <;> linarith

/-- Directions in a balanced three-tag comparison are either a cycle or all ties. -/
theorem cycle_or_tie (p01 p02 p10 p12 p20 p21 : ℝ)
    (h0 : p01 + p02 = p10 + p20) (h1 : p10 + p12 = p01 + p21) :
    (p01 > p10 ∧ p12 > p21 ∧ p20 > p02) ∨
    (p01 < p10 ∧ p12 < p21 ∧ p20 < p02) ∨
    (p01 = p10 ∧ p12 = p21 ∧ p20 = p02) := by
  obtain ⟨a, b⟩ := balanced_differences p01 p02 p10 p12 p20 p21 h0 h1
  rcases lt_trichotomy p01 p10 with h | h | h
  · exact Or.inr (Or.inl ⟨h, by linarith, by linarith⟩)
  · exact Or.inr (Or.inr ⟨h, by linarith, by linarith⟩)
  · exact Or.inl ⟨h, by linarith, by linarith⟩

end OPH.MamenasVisser.BalancedArrival
