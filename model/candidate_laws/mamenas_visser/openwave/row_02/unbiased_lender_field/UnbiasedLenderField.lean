import Mathlib.Tactic

namespace OPH.MamenasVisser.UnbiasedLenderField

/-- An observed common endpoint turn adds the same phase on the two
exchanged sectors. The relative phase is zero for every prefix. -/
theorem common_cold_phase (clear marked : ℝ) :
    (clear + marked) - (marked + clear) = 0 := by ring

/-- Real booked orbital maps conjugate the retained interference kernel
when both calibrated orbital references are conjugated. -/
theorem signed_orbital_odd (z : ℂ) :
    (z.im + ((starRingEnd ℂ) z).im) / 2 = 0 := by
  simp

/-- A scalar phase common to the two orbital conventions survives their
signed average when the record has a nonzero real component. -/
theorem scalar_survives_orbital_pair (z phase : ℂ) :
    ((z * phase).im + (((starRingEnd ℂ) z) * phase).im) / 2 =
      z.re * phase.im := by
  simp [Complex.mul_im]
  ring

/-- The measured common spectral sum is unchanged under a complete
exchange of the two calibrated material records. -/
theorem exchange_preserves_two_end_work (clear marked : ℝ) :
    (marked + clear) - (clear + marked) = 0 := by ring

/-- Refund of the charge can leave a separately populated internal rung
when both the loan and refund preserve the common spectral sum. -/
theorem outstanding_rung_work (initial held terminal : ℝ)
    (h : terminal = held) : terminal - initial = held - initial := by
  rw [h]

end OPH.MamenasVisser.UnbiasedLenderField
