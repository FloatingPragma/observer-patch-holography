import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.SurveyBounds

/-- A fixed lower speed bound plus the largest interior optical extra
gives a range box without knowing which tested lapse is present. -/
theorem range_interval {d flight low high Fmin Fmax extra : ℝ}
    (positiveMin : 0 < Fmin) (positiveMax : 0 < Fmax)
    (directLower : Fmin*d ≤ flight) (straightUpper : flight ≤ Fmax*d+extra)
    (readLow : low ≤ flight) (readHigh : flight ≤ high) :
    (low-extra)/Fmax ≤ d ∧ d ≤ high/Fmin := by
  constructor
  · apply (div_le_iff₀ positiveMax).2
    linarith [readLow.trans straightUpper]
  · apply (le_div_iff₀ positiveMin).2
    linarith [directLower.trans readHigh]

/-- Subtract squared radial ranges so that the unknown squared position
drops out. Summing this component identity gives the survey equations. -/
theorem anchor_coordinate (x a b : ℝ) :
    (x-a)^2-(x-b)^2+b^2-a^2 = 2*(b-a)*x := by ring

/-- A positive causal witness before and after a candidate leaves no
possible time if their outer bounds cross. -/
theorem incompatible_window {lower upper : ℝ} (separated : upper < lower) :
    ¬ ∃ t : ℝ, lower ≤ t ∧ t ≤ upper :=
  fun ⟨_, a, b⟩ => (not_lt_of_ge (a.trans b)) separated

assert_no_sorry range_interval
assert_no_sorry anchor_coordinate
assert_no_sorry incompatible_window
end OPH.ReciprocalSeam.SurveyBounds
