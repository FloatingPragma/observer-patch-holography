import Mathlib.Analysis.Complex.Basic

namespace OPH.MamenasVisser.BridgeWorkHolonomy

/-- The marked battery and the single marked output fix its returned
rung. A zero change restores that initial calibrated rung. -/
theorem zero_marked_work_preserves_rung (before after ready paid : ℤ)
    (conserved : before + ready = after + paid) (zero : paid = ready) :
    after = before := by
  omega

/-- Two nonzero returns along a common scalar phase have vanishing
imaginary wedge even when their real gains differ. -/
theorem common_phase_zero_wedge (a b : ℝ) (phase : ℂ) :
    (((a : ℂ) * phase) * star ((b : ℂ) * phase)).im = 0 := by
  simp [Complex.mul_im, Complex.mul_re]
  ring

/-- The source-blind address control affects a phase comparison and
retains the separate work population of each branch. -/
theorem counter_phase_preserves_bin (phase branch : ℂ)
    (unit : Complex.normSq phase = 1) :
    Complex.normSq (phase * branch) = Complex.normSq branch := by
  rw [Complex.normSq_mul, unit, one_mul]

end OPH.MamenasVisser.BridgeWorkHolonomy
