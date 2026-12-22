import Mathlib.Tactic

namespace OPH.MamenasVisser.PhysicalScale

/-- A change of physical energy unit compensated in the time unit leaves the
    dimensionless phase in all coherent detector amplitudes unchanged. -/
theorem same_phase (energy time scale : ℝ) (h : scale ≠ 0) :
    (scale * energy) * (time / scale) = energy * time := by
  field_simp

/-- A dimensionless mass ratio is fixed under the same physical rescaling. -/
theorem same_mass_ratio (light middle scale : ℝ) (h : scale ≠ 0) :
    (scale * light) / (scale * middle) = light / middle := by
  rw [mul_div_mul_left _ _ h]

/-- A nonzero calibrated reference gap uniquely fixes the energy scale. -/
theorem one_standard (gap energy a b : ℝ) (h : gap ≠ 0)
    (ha : a * gap = energy) (hb : b * gap = energy) : a = b :=
  mul_right_cancel₀ h (ha.trans hb.symm)

end OPH.MamenasVisser.PhysicalScale
