import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.ClockTransfer

/-- Two genuine return trips enclose the remote dates on one observer's
clock, whatever fraction of each trip was spent on its outward leg. -/
theorem two_returns (s₁ s₂ r₁ r₂ t₁ t₂ : ℝ)
    (a : s₁ < t₁) (b : t₁ < r₁) (c : s₂ < t₂) (d : t₂ < r₂) :
    s₂ - r₁ < t₂ - t₁ ∧ t₂ - t₁ < r₂ - s₁ := by
  constructor <;> linarith only [a, b, c, d]

/-- Any single linear rate fitting two open causal brackets obeys a
pairwise slope bound. Each book may choose its own origin. -/
theorem rate_window (a b i j lᵢ uᵢ lⱼ uⱼ : ℝ) (ij : i < j)
    (left : lᵢ < a + b*i ∧ a + b*i < uᵢ)
    (right : lⱼ < a + b*j ∧ a + b*j < uⱼ) :
    (lⱼ-uᵢ)/(j-i) < b ∧ b < (uⱼ-lᵢ)/(j-i) := by
  have pos : 0 < j-i := sub_pos.mpr ij
  constructor
  · apply (div_lt_iff₀ pos).mpr
    linarith only [right.1, left.2]
  · apply (lt_div_iff₀ pos).mpr
    linarith only [left.1, right.2]

assert_no_sorry two_returns
assert_no_sorry rate_window
end OPH.ClockTransfer
