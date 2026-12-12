import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.Row02.LightBalance

/-- Subtract the upper port from the lower. Both probabilities are joint
readings with the same positive calibration factor. -/
theorem odd_contrast {down up k δ d : ℝ} (hk : 0 < k)
    (hd : down = k * (1 + Real.cos (δ - d)))
    (hu : up = k * (1 + Real.cos (δ + d))) :
    (down - up) / (2 * k) = Real.sin δ * Real.sin d := by
  apply (div_eq_iff (mul_ne_zero two_ne_zero hk.ne')).mpr
  rw [hd, hu, Real.cos_sub, Real.cos_add]
  ring

/-- Two measured works ending at C predict the held reading from A to B
when the three apertures share one energy scale. -/
theorem held_work {A B C Wac Wbc : ℝ} (hac : Wac = C - A) (hbc : Wbc = C - B) :
    Wac - Wbc = B - A := by
  rw [hac, hbc]
  ring

/-- The same stock is present at both ends of every move. -/
theorem rest_offset (source target offset : ℝ) :
    (target + offset) - (source + offset) = target - source := by
  ring

/-- For a stable target initially at rest and no other source of work,
the unchanged rest term cancels and the recoil cost is nonnegative. -/
theorem no_free_balance {I O K : ℝ} (h : I < O) (hK : 0 ≤ K) : I ≠ O + K :=
  (h.trans_le (le_add_of_nonneg_right hK)).ne

end ReciprocalSeam.Row02.LightBalance
