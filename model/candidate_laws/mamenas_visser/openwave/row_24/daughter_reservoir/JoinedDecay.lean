import Mathlib.Tactic

namespace OPH.MamenasVisser.JoinedDecay

/-- Each committed oriented link reading adds one stock loss at the
source and one gain at the destination. Adjacent appointments telescope. -/
theorem timed_flux (a₀ a₁ a₂ b₀ b₁ b₂ j₁ j₂ : ℝ)
    (source₁ : a₀ - a₁ = j₁) (source₂ : a₁ - a₂ = j₂)
    (dest₁ : b₁ - b₀ = j₁) (dest₂ : b₂ - b₁ = j₂) :
    a₀-a₂ = j₁+j₂ ∧ b₂-b₀ = j₁+j₂ := by
  constructor <;> linarith

/-- Every separately calibrated sum is either strictly below the emitted
interval or strictly above it. This provides a finite exclusion for two
positive occupied modes in that particular dictionary. -/
theorem excluded_mode_sum
    (energy x y elo ehi xlo xhi ylo yhi : ℝ)
    (E : elo ≤ energy ∧ energy ≤ ehi)
    (X : xlo ≤ x ∧ x ≤ xhi) (Y : ylo ≤ y ∧ y ≤ yhi)
    (separated : xhi+yhi < elo ∨ ehi < xlo+ylo) : x+y ≠ energy := by
  intro h
  rcases separated with habove | hbelow <;> linarith [E.1,E.2,X.1,X.2,Y.1,Y.2]

end OPH.MamenasVisser.JoinedDecay
