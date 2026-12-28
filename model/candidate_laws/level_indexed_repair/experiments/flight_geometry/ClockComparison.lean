import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace FlightGeometry

/-- The eight ordered receptions admit causal connectors of nonnegative duration.
Supremal proper time is superadditive on such a chain. The three inner spans
admit the actual detector worldlines as causal comparison curves. -/
theorem clock_contrast (d : ℕ → ℕ → ℝ)
    (nonnegative : ∀ i j, i ≤ j → 0 ≤ d i j)
    (paste : ∀ i j k, i ≤ j → j ≤ k → d i j + d j k ≤ d i k)
    (a₁ a₂ b₁ b₂ c : ℝ)
    (ha : a₁ ≤ d 1 2) (hb : b₂ ≤ d 3 4) (hc : c ≤ d 5 6) :
    c ≤ (d 0 3 - b₁) + (d 2 7 - a₂) + (a₂ - a₁) - (b₂ - b₁) := by
  have left : a₁ ≤ d 0 3 := by
    linarith [paste 0 1 3 (by decide) (by decide),
      paste 1 2 3 (by decide) (by decide),
      nonnegative 0 1 (by decide), nonnegative 2 3 (by decide)]
  have right : b₂ + c ≤ d 2 7 := by
    linarith [paste 2 3 7 (by decide) (by decide),
      paste 3 4 7 (by decide) (by decide),
      paste 4 5 7 (by decide) (by decide),
      paste 5 6 7 (by decide) (by decide),
      nonnegative 2 3 (by decide), nonnegative 4 5 (by decide),
      nonnegative 6 7 (by decide)]
  linarith

theorem fixed_rates (a b c g₁₀ g₄₂ : ℝ)
    (early : a ≤ b + g₄₂) (late : b + c ≤ a + g₁₀) :
    c / 2 ≤ g₁₀ ∨ c / 2 ≤ g₄₂ := by
  by_cases h : c / 2 ≤ g₁₀
  · exact Or.inl h
  · exact Or.inr (by linarith)

end FlightGeometry
