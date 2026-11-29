import Mathlib

namespace OPH.MamenasVisser.EmissionFlight

/-- A cosine dispersion in an envelope is referred to a specified clock;
    restoring its independently observable common phase also changes the squared frequency. -/
theorem clock_offset (carrier rest phase : ℝ) :
    (carrier - phase)^2 - (carrier - rest)^2 =
      (phase - rest) * (phase + rest - 2*carrier) := by ring

/-- At the lower rest branch the lab frequency can decrease on the first moving band. -/
theorem lower_branch_drops {carrier rest phase : ℝ}
    (growing : rest < phase) (low : phase + rest < 2*carrier) :
    (carrier - phase)^2 < (carrier - rest)^2 := by
  have h := mul_neg_of_pos_of_neg (sub_pos.mpr growing) (sub_neg.mpr low)
  rw [← clock_offset] at h
  linarith

/-- Reading the superposition basis on an emitted lower clock mode
    can increase its mean calibrated energy. All symbols refer to the same three-level meter. -/
theorem polarization_energy (gap : ℝ) :
    (gap + 2 * gap) / 2 - gap = gap / 2 := by ring

end OPH.MamenasVisser.EmissionFlight
