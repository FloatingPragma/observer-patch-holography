import OPHScreen.ClockedMatterWaveRecords
import Mathlib

namespace OPH.MamenasVisser.EnvelopeEcho

/-- Two copies of a two-mode map act on the antisymmetric calibration ray
    by its determinant. The four tensor coefficients are explicit. -/
theorem antisymmetric_pair (a b c d : ℂ) :
    a*b-b*a=0 ∧ a*d-b*c=a*d-b*c ∧
    c*b-d*a=-(a*d-b*c) ∧ c*d-d*c=0 := by
  constructor
  · ring
  constructor
  · rfl
  constructor <;> ring

/-- A genuinely common nonzero admitted amplitude cancels from a measured
    source/reference ratio. This does not apply to mode-dependent attenuation. -/
theorem common_gain_ratio (z gain attenuation : ℂ)
    (hg : gain ≠ 0) (ha : attenuation ≠ 0) :
    (attenuation*z)/(attenuation*gain)=z/gain := by
  field_simp

/-- Once the trace phase is removed by its independent clock readout,
    the measured cosine law consumes the existing finite OPH phase theorem. -/
theorem centered_phase_shell {phase rest place : ℝ}
    (measured : Real.cos phase=Real.cos rest*Real.cos place) :
    Real.sin (phase/2)^2 = Real.sin (rest/2)^2 +
      Real.cos rest * Real.sin (place/2)^2 := by
  have same : Real.cos phase =
      Real.cos (Real.pi/2)*Real.cos (Real.pi/2-rest) +
      Real.sin (Real.pi/2)*Real.sin (Real.pi/2-rest)*Real.cos place := by
    simpa [Real.sin_sub,Real.cos_pi_div_two,Real.sin_pi_div_two] using measured
  have shell := OPH.ClockedMatterWave.lattice_phase_shell same
  rw [show (Real.pi/2-(Real.pi/2-rest))/2=rest/2 by ring] at shell
  simpa [Real.sin_sub,Real.cos_pi_div_two,Real.sin_pi_div_two] using shell

/-- A common clock phase changes raw squared laboratory frequencies even
    when the centered gap grows normally with momentum. -/
theorem raw_squared_offset (common rest moving : ℝ) :
    (common-moving)^2-(common-rest)^2 =
      (moving-rest)*(moving+rest-2*common) := by ring

end OPH.MamenasVisser.EnvelopeEcho
