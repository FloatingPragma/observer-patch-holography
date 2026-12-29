import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.DelayBracket

/-- The named receiver registers the two marks outside its science receipt
and issue, in that order. Each mark arrives after its own transit delay.
Express both emission dates and the two delays in the receiver's timing model. -/
theorem outer {e₁ e₂ d₁ d₂ a b δ : ℝ}
    (first : e₁ + d₁ ≤ a) (science : a ≤ b) (last : b ≤ e₂ + d₂)
    (variation : d₂ - d₁ ≤ δ) :
    0 ≤ b - a ∧ b - a ≤ (e₂ - e₁) + δ := by
  constructor <;> linarith

/-- Two independently received marks inside the science span place a lower
bound on the interval on the run bearing those marks. -/
theorem inner {e₂ e₃ d₂ d₃ a b δ : ℝ}
    (afterReceipt : a ≤ e₂ + d₂) (beforeIssue : e₃ + d₃ ≤ b)
    (variation : d₂ - d₃ ≤ δ) :
    (e₃ - e₂) - δ ≤ b - a := by
  linarith

/-- Both endpoints of this outer duration are at the same pilot, when the
middle and pilot share a stationary timing scale. The first mark is sent
before the science receipt. Its acknowledgment returns after the issue. -/
theorem round_trip {sent a b received : ℝ}
    (outward : sent ≤ a) (science : a ≤ b) (returning : b ≤ received) :
    0 ≤ b - a ∧ b - a ≤ received - sent := by
  constructor <;> linarith

end OPH.DelayBracket
