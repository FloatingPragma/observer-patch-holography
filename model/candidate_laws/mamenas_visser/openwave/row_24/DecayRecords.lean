import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.DecayRecords

/-- For any nonnegative branching fraction times one fixed detection efficiency,
the cumulative yield at two equal intervals with a common survivor fraction
is at most twice the single-interval yield. -/
theorem double_interval_limit (branch survive : ℝ) (hb : 0 ≤ branch) :
    branch * (1 - survive ^ 2) ≤ 2 * (branch * (1 - survive)) := by
  calc
    branch * (1 - survive ^ 2)
        = 2 * (branch * (1 - survive)) - branch * (1-survive)^2 := by ring
    _ ≤ _ := sub_le_self _ (mul_nonneg hb (sq_nonneg _))

/-- A positive measured lower bound rules out every constant-survival fit
with a single nonnegative branch and efficiency factor. -/
theorem positive_excess_excludes_fit {f₁ f₂ bound : ℝ}
    (hpos : 0 < bound) (hdata : bound ≤ f₂ - 2 * f₁) :
    ¬ ∃ b z : ℝ, 0 ≤ b ∧ f₁ = b * (1-z) ∧ f₂ = b * (1-z^2) := by
  rintro ⟨b, z, hb, rfl, rfl⟩
  linarith [double_interval_limit b z hb]

end OPH.MamenasVisser.DecayRecords

