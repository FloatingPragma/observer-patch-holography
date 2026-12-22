import Mathlib

namespace BeforeSignCurrent

open scoped ComplexConjugate

/-- The relative phase of a retained pointer is invisible to its sharp sign
probability. The separate phase-sensitive detector need not be invariant. -/
theorem sharp_sign_phase_blind (amplitude realPhase imaginaryPhase : ℚ)
    (unit : realPhase ^ 2 + imaginaryPhase ^ 2 = 1) :
    (realPhase * amplitude)^2 + (imaginaryPhase * amplitude)^2 = amplitude^2 := by
  calc
    _ = (realPhase^2 + imaginaryPhase^2) * amplitude^2 := by ring
    _ = _ := by rw [unit, one_mul]

/-- The complementary auxiliary records have zero signed mean when pooled.
Keeping the records separately retains the calibrated odd correlation. -/
theorem opposite_tags (current : ℚ) :
    (current / 2 + (-current) / 2 = 0) ∧
    (current / 2 - (-current) / 2 = current) := by
  constructor <;> ring

/-- The old pointer has a nonzero sign error on a true parity input after
the selected weak phase read. There are two equally weighted output tags. -/
theorem old_pointer_error (offDiagonalSquare : ℚ)
    (calibration : offDiagonalSquare = 1 / 20) :
    offDiagonalSquare + offDiagonalSquare = 1 / 10 := by
  rw [calibration]
  norm_num

/-- A fresh sharp parity projection makes the two one-rung amplitudes equal
or opposite in phase and removes the imaginary current. -/
theorem fresh_commit_has_no_imaginary_current (amplitude : ℂ) (sign : ℝ) :
    (conj amplitude * ((sign : ℂ) * amplitude)).im = 0 := by
  simp [Complex.mul_im, Complex.mul_re]
  ring

end BeforeSignCurrent
