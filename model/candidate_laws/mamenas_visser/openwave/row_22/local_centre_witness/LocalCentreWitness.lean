import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.LocalCentreWitness

/-- A route phase common to both local arms leaves each early lamp law
unaltered. The joined work reading may be held fixed in this statement. -/
theorem outside_phase_invariant (sensed reference phase : ℂ)
    (unit : Complex.normSq phase = 1) :
    Complex.normSq (phase * reference + phase * sensed) =
      Complex.normSq (reference + sensed) := by
  rw [← mul_add, Complex.normSq_mul, unit, one_mul]

/-- The reference reference makes a phase confined to the sensing rail
observable. Choose the analyzer phase to read either quadrature. -/
theorem protected_rail_contrast (amplitude phase analyzer : ℂ) :
    Complex.normSq (amplitude + analyzer * (phase * amplitude)) -
      Complex.normSq (amplitude - analyzer * (phase * amplitude)) =
      4 * Complex.normSq amplitude * (analyzer * phase).re := by
  simp [Complex.normSq_apply, Complex.mul_re, Complex.mul_im]
  ring

/-- A reference-rail phase and a compensating exterior phase reproduce
the active-end amplitude and the reference amplitude simultaneously.
An untrusted reference and routing path can imitate the material phase. -/
theorem reference_and_route_spoof (sensed reference phase inverse : ℂ)
    (cancel : phase * inverse = 1) :
    (phase * sensed, phase * (inverse * reference)) = (phase * sensed, reference) := by
  rw [← mul_assoc phase inverse reference, cancel, one_mul]

/-- A copied rail label makes the two rail contributions add as
populations, removing the sign contrast even at fixed work. -/
theorem copied_rail_no_contrast (sensed reference : ℂ) :
    Complex.normSq reference + Complex.normSq sensed =
      Complex.normSq reference + Complex.normSq (-sensed) := by
  simp

end OPH.MamenasVisser.LocalCentreWitness
