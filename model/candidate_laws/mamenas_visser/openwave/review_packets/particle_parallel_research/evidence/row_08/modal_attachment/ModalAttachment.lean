import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.ModalAttachment

/-- A measured periodic real mode has a bounded counting-metric step. -/
theorem periodic_mode_window (h lambda theta : ℝ)
    (mode : 2 - 2 * Real.cos theta = h ^ 2 * lambda) :
    h ^ 2 * lambda ≤ 4 := by
  have bound := Real.neg_one_le_cos theta
  linarith

/-- The lower endpoint of a calibrated step can exclude a second periodic
    mode without resolving any downstream radiation detector. -/
theorem common_step_excluded (h lambda theta lower : ℝ)
    (positive : 0 ≤ lambda) (calibration : lower ≤ h ^ 2)
    (excess : 4 < lower * lambda)
    (mode : 2 - 2 * Real.cos theta = h ^ 2 * lambda) : False := by
  have window := periodic_mode_window h lambda theta mode
  have lowerBound := mul_le_mul_of_nonneg_right calibration positive
  linarith

end OPH.MamenasVisser.ModalAttachment
