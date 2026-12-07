import Mathlib.Tactic

namespace OPH.ReciprocalSeam.GuardedPassage

/-- The sole excess stock inside the guide is at B whenever both observers
agree on acceptance. The statement uses source/receiver counts only. -/
theorem accepted_transfer
    (launched beforeGuard afterGuard otherGuide : ℕ)
    (atMostOne : launched ≤ 1)
    (closed : beforeGuard + launched = afterGuard + 1 + otherGuide)
    (retained : afterGuard = beforeGuard) :
    launched = 1 ∧ otherGuide = 0 := by omega

/-- A guard that gives up one stock can trigger the receiver on an empty guide. -/
theorem bare_blank_origin (beforeGuard afterGuard otherGuide : ℕ)
    (atMostOne : beforeGuard ≤ 1)
    (blank_hit : beforeGuard = afterGuard + 1 + otherGuide) :
    beforeGuard = 1 ∧ afterGuard = 0 ∧ otherGuide = 0 := by omega

/-- Opposite native quarter-turn analyzers turn the two readings into
the local incoming probability current, with all other outcomes retained. -/
theorem current_from_quadratures (p q j plus minus : ℝ)
    (forward : plus = (p+q)/2+j) (reverse : minus = (p+q)/2-j) :
    (plus-minus)/2 = j := by linarith

end OPH.ReciprocalSeam.GuardedPassage
