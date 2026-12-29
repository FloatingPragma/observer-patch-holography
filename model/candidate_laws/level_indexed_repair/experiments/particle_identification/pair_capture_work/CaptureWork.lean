import Mathlib.Tactic

/-! P is the external grant price of the same complete-turn task. For a
settled opening with only the two detector vacancies, a retained science
unit reduces that price by one. The other science units reach a collector.
The hypotheses allow any nonnegative source inputs, and any change of the
individual trajectories or terminal door phases consistent with them. -/
namespace OPH.PairCaptureWork

theorem connected_work {p₀ p₁ p₂ p₁₂ l₀ l₁ l₂ l₁₂ n₁ n₂ k : ℤ}
    (blank : p₀ = k + l₀)
    (first : p₁ = k - n₁ + l₁) (second : p₂ = k - n₂ + l₂)
    (pair : p₁₂ = k - n₁ - n₂ + l₁₂) :
    p₁ + p₂ - p₁₂ - p₀ = l₁ + l₂ - l₁₂ - l₀ := by omega

/-- Changing a work unit changes every term by the same scale; an
accounting residual of zero stays zero at any fixed calibration. -/
theorem priced_excess {p₀ p₁ p₂ p₁₂ l₀ l₁ l₂ l₁₂ unit : ℝ}
    (balance : p₁ + p₂ - p₁₂ - p₀ = l₁ + l₂ - l₁₂ - l₀) :
    unit * (p₁ + p₂ - p₁₂ - p₀) - unit * (l₁ + l₂ - l₁₂ - l₀) = 0 := by
  rw [balance]; ring

end OPH.PairCaptureWork
