/-
The Shannon entropy of one home reading against the quarter-area coefficient, and the capacity route of
the vacuum amplitude. Check from the RER root with

  (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/horizon_area/JournalEntropy.lean)

(1) The sharp home reading of one cell, drawn with the supplied probabilities 1/7, 5/7 and 1/7, has a
    Shannon entropy of at least 22/49 nats. That exceeds `pixel / 4` for every cell calibration up to
    1.7 Planck areas; the declared value is 1.6309682414.
(2) The capacity route with an entropy of `rate` nats per cell gives the vacuum amplitude
    `3 pi / (rate * cells)`, and it equals the amplitude of the calibrated screen exactly at
    `rate = pixel / 4`.
The quantity in (1) is a Shannon entropy over a supplied preparation. The capacity in the papers is the
logarithm of a count of recoverable messages. The file compares numbers; it identifies no record count
with a horizon, and it does not formalize the additivity of entropy over independent draws.
-/
import ObserverPatchHolography.EinsteinBranch.ObservedSphere
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.JournalEntropy

/-- Shannon entropy in nats of one sharp home reading with probabilities 1/7, 5/7, 1/7. -/
noncomputable def homeEntropy : ℝ := (2 / 7) * Real.log 7 + (5 / 7) * Real.log (7 / 5)

/-- `log x ≥ 1 - 1/x` gives a rational floor. -/
theorem homeEntropy_lower : (22 : ℝ) / 49 ≤ homeEntropy := by
  have h₇ := Real.one_sub_inv_le_log_of_pos (show (0 : ℝ) < 7 by norm_num)
  have h₇₅ := Real.one_sub_inv_le_log_of_pos (show (0 : ℝ) < 7 / 5 by norm_num)
  norm_num at h₇ h₇₅
  unfold homeEntropy
  linarith

/-- Any cell calibration up to 1.7 Planck areas has a quarter-area coefficient below the Shannon entropy
of one home reading. -/
theorem quarter_area_below_home_entropy {pixel : ℝ} (hp : pixel ≤ 17 / 10) :
    pixel / 4 < homeEntropy := by
  have := homeEntropy_lower
  linarith

/-- The capacity route with an entropy of `rate` nats per cell on `cells` cells. -/
theorem amplitude_from_rate {ell area entropy curvature cells rate : ℝ}
    (ell_ne : ell ≠ 0) (curvature_ne : curvature ≠ 0)
    (entropy_readback : entropy = area / (4 * ell ^ 2))
    (horizon_area : area = 12 * Real.pi / curvature)
    (count : entropy = rate * cells) :
    curvature * ell ^ 2 = 3 * Real.pi / (rate * cells) := by
  rw [← count]
  exact OPH.EinsteinBranch.ObservedSphere.vacuum_amplitude ell_ne curvature_ne entropy_readback horizon_area

/-- That amplitude equals the amplitude of the calibrated screen exactly at the quarter-area rate. -/
theorem amplitude_equal_iff_quarter_rate {cells pixel rate : ℝ}
    (hC : 0 < cells) (hp : 0 < pixel) (hr : 0 < rate) :
    3 * Real.pi / (rate * cells) = 12 * Real.pi / (cells * pixel) ↔ rate = pixel / 4 := by
  have hπ := Real.pi_pos
  constructor
  · intro h
    rw [div_eq_div_iff (by positivity) (by positivity)] at h
    have h' : (Real.pi * cells) * pixel = (Real.pi * cells) * (4 * rate) := by
      linear_combination h / 3
    have := mul_left_cancel₀ (by positivity : Real.pi * cells ≠ 0) h'
    linarith
  · rintro rfl
    field_simp
    ring

assert_no_sorry homeEntropy_lower
assert_no_sorry quarter_area_below_home_entropy
assert_no_sorry amplitude_from_rate
assert_no_sorry amplitude_equal_iff_quarter_rate

end ReciprocalSeam.JournalEntropy

#print axioms ReciprocalSeam.JournalEntropy.homeEntropy_lower
#print axioms ReciprocalSeam.JournalEntropy.quarter_area_below_home_entropy
#print axioms ReciprocalSeam.JournalEntropy.amplitude_from_rate
#print axioms ReciprocalSeam.JournalEntropy.amplitude_equal_iff_quarter_rate
