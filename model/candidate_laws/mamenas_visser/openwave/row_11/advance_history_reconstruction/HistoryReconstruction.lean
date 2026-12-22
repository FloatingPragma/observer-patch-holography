import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.HistoryReconstruction

/-- Two unread-meter outcome frequencies with distinct visibilities identify
    their common pre-visibility interference contribution. -/
theorem recover_interference (T C V W S R : ℝ)
    (hS : S = T + V * C) (hR : R = T + W * C) (hVW : V - W ≠ 0) :
    (S - R) / (V - W) = C := by
  apply (div_eq_iff hVW).2
  rw [hS, hR]
  ring

/-- A passive noisy tag applied to definite material routes fixes the
    unadvanced weight from the calibrated gain and two indications. -/
theorem passive_unadvanced (A B plus minus gain : ℝ) (hg : gain ≠ 0)
    (hplus : plus = ((1 - gain) * A + (1 + gain) * B) / 2)
    (hminus : minus = ((1 + gain) * A + (1 - gain) * B) / 2) :
    (plus + minus - (plus - minus) / gain) / 2 = A := by
  have hdiff : (plus - minus) / gain = B - A := by
    apply (div_eq_iff hg).2
    rw [hplus, hminus]
    ring
  rw [hdiff, hplus, hminus]
  ring

/-- An observed negative inversion excludes nonnegative definite routes with
    the calibrated, outcome-independent passive response. -/
theorem negative_excludes_passive (A B plus minus gain : ℝ)
    (hg : gain ≠ 0) (hA : 0 ≤ A)
    (hplus : plus = ((1 - gain) * A + (1 + gain) * B) / 2)
    (hminus : minus = ((1 + gain) * A + (1 - gain) * B) / 2)
    (hnegative : (plus + minus - (plus - minus) / gain) / 2 < 0) : False := by
  rw [passive_unadvanced A B plus minus gain hg hplus hminus] at hnegative
  exact not_lt_of_ge hA hnegative

end OPH.MamenasVisser.HistoryReconstruction
