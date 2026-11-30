import Mathlib

namespace JointCurrentAperture

open scoped ComplexConjugate

/-- After either sharp comparison sign, the two one-rung amplitudes have
the same or opposite phase. The imaginary boundary reading vanishes. -/
theorem retained_sign_has_zero_current (amplitude : ℂ) (sign : ℝ) :
    (conj amplitude * ((sign : ℂ) * amplitude)).im = 0 := by
  simp [Complex.mul_im, Complex.mul_re]
  ring

/-- Independent local unsharp pointers suppress the joint phase twice.
Their calibrated gain is 16/25 at the chosen pointer strength. -/
theorem two_pointer_gain (current : ℚ) :
    ((4 / 5) * ((4 / 5) * current)) / (16 / 25) = current := by
  ring

/-- Each local positive pointer is calibrated independently on a cold and
an occupied specimen. Its first moment gives the endpoint's mean energy. -/
theorem occupation_from_pointer (occupation : ℚ) :
    (((3 / 5) * (2 * occupation - 1)) / (3 / 5) + 1) / 2 = occupation := by
  ring

/-- In the admitted one-rung sector the sum of the two energies is one.
The source debit and receiver credit agree when the partition is read
against an initially cold receiver. -/
theorem one_rung_budget (source receiver : ℚ) (conserved : source + receiver = 1) :
    1 - source = receiver := by
  linarith

end JointCurrentAperture
