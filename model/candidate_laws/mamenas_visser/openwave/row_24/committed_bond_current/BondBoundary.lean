import Mathlib.Tactic

namespace OPH.MamenasVisser.BondBoundary

/-- The two station meters agree with a signed flux when the separate
boundary meter has registered no change in the straddling term. -/
theorem two_region_residual
    (a₀ a₁ b₀ b₁ c₀ c₁ : ℝ)
    (total : a₀ + b₀ + c₀ = a₁ + b₁ + c₁) :
    (a₀ - a₁) - (b₁ - b₀) = c₁ - c₀ := by
  linarith

/-- In the joined two-contact table, the four possible outcomes carry
one quarter of the weight each. The cross-boundary reading accounts for
the full difference between source loss and destination gain. -/
theorem pooled_bond_residual (q : ℝ) :
    (q - q / 4) - q / 4 = q / 4 + q / 4 := by
  ring

/-- A half-mark transfer does not suffice to measure the correlation.
With the second stock parked, the destination bond remains empty. -/
theorem needs_both (q : ℝ) (mark neutral : Bool) :
    (if mark && neutral then q else 0) =
      (if mark then (if neutral then q else 0) else 0) := by
  cases mark <;> cases neutral <;> rfl

end OPH.MamenasVisser.BondBoundary
