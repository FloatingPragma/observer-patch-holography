import Mathlib

namespace OPH.MamenasVisser.RetainedMomentumAperture

/-- The two opposite aperture phases differ only through the imaginary
part of the interference between the two addressed locations. -/
theorem signed_fringe (interference : ℂ) (c s : ℝ) :
    (interference * ⟨c, -s⟩).re - (interference * ⟨c, s⟩).re =
      2 * interference.im * s := by
  simp only [Complex.mul_re]
  ring

/-- A real interference term, including zero after a sharp location
selection, gives equal probabilities at the opposite spatial phases. -/
theorem real_fringe_even (interference : ℂ) (c s : ℝ)
    (standing : interference.im = 0) :
    (interference * ⟨c, -s⟩).re = (interference * ⟨c, s⟩).re := by
  apply sub_eq_zero.mp
  rw [signed_fringe, standing, mul_zero, zero_mul]

end OPH.MamenasVisser.RetainedMomentumAperture
