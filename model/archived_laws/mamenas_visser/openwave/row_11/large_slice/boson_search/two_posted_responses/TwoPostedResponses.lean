import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.TwoPostedResponses

/-- A conditional second word changes the joint record whenever the
calibrated first word has positive probability. -/
theorem changed_joint_word {first second₁ second₂ : ℝ}
    (present : first ≠ 0) (different : second₁ ≠ second₂) :
    first * second₁ ≠ first * second₂ := by
  intro agreed
  exact different (mul_left_cancel₀ present agreed)

/-- A direction invisible to the first mean can still give a nonzero
two-visit response minor through the conditional second mean. -/
theorem two_visit_minor {firstPolar secondPolar secondAzimuth : ℝ}
    (polar : firstPolar ≠ 0) (azimuth : secondAzimuth ≠ 0) :
    firstPolar * secondAzimuth - 0 * secondPolar ≠ 0 := by
  simpa only [zero_mul, sub_zero] using mul_ne_zero polar azimuth

open scoped BigOperators

/-- The complete joint word law suffices for every terminal statistic
implemented by a calibrated local read at fixed public words. -/
theorem fixed_words_explain_read {Word₁ Word₂ : Type*}
    [Fintype Word₁] [Fintype Word₂]
    (law₁ law₂ : Word₁ → Word₂ → ℝ)
    (read : Word₁ → Word₂ → ℝ) (same : law₁ = law₂) :
    (∑ n, ∑ m, law₁ n m * read n m) = ∑ n, ∑ m, law₂ n m * read n m := by
  rw [same]

end OPH.MamenasVisser.TwoPostedResponses
