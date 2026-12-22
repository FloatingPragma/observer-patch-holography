import Mathlib

namespace OPH.MamenasVisser.SuccessiveOpticalApertures

/-- A cold-source projection followed by a collector with only its relay
column left makes an upstream clock phase common to every local analyzer. -/
theorem cold_source_cancels_phase
    (left right relay phase : ℂ) (unitPhase : Complex.normSq phase = 1) :
    Complex.normSq (left * (phase * relay) + right * (phase * relay)) =
      Complex.normSq (left * relay + right * relay) := by
  have common : left * (phase * relay) + right * (phase * relay) =
      phase * (left * relay + right * relay) := by ring
  rw [common, Complex.normSq_mul, unitPhase, one_mul]

/-- Opposite clock settings cancel when both act on the same surviving
relative arm. The other off-diagonal records can retain either setting. -/
theorem opposite_clock_settings (arm early late : ℂ) (opposite : late * early = 1) :
    late * (early * arm) = arm := by rw [← mul_assoc, opposite, one_mul]

end OPH.MamenasVisser.SuccessiveOpticalApertures
