import Mathlib.Analysis.Complex.Basic

set_option autoImplicit false

namespace OPH.MamenasVisser.OpticalPhase

/-- A unit rephasing of the amplitude of a terminal ray cannot change its click law. -/
theorem terminal_intensity (phase amplitude : ℂ) (h : ‖phase‖ = 1) :
    ‖phase * amplitude‖ ^ 2 = ‖amplitude‖ ^ 2 := by
  rw [norm_mul, h, one_mul]

/-- The product of the conjugate left phase and the right phase leaves the
    next shared minus probability unchanged. The left phase is already conjugated. -/
theorem minus_probability (left right overlap : ℂ)
    (hl : ‖left‖ = 1) (hr : ‖right‖ = 1) :
    (1 - ‖left * right * overlap‖ ^ 2) / 2 = (1 - ‖overlap‖ ^ 2) / 2 := by
  rw [norm_mul, norm_mul, hl, hr, one_mul, one_mul]

end OPH.MamenasVisser.OpticalPhase
