import Mathlib

namespace ReciprocalSeam.VacuumReference

/-- A scalar source is fixed by the weak central involution. A single
weak fundamental changes sign, so a covariant conversion amplitude is zero. -/
theorem scalar_single_amplitude_zero (a : ℂ) (centre : a = -a) : a = 0 := by
  linear_combination (1 / 2 : ℂ) * centre

/-- For target preparations made only of native weak and colour stocks,
a common-hypercharge singlet leaves this weak-energy offset invisible. -/
theorem neutral_native_threshold_blind (weak colour shift : ℚ)
    (neutral : 2 * colour = 3 * weak) :
    shift * (weak - 2 * colour / 3) = 0 := by
  have h : weak - 2 * colour / 3 = 0 := by linarith
  rw [h, mul_zero]

/-- A line that creates the target and its compensator can measure their
sum, but cannot allocate the energy to either component on its own. -/
theorem same_joint_line (target reference shift : ℚ) :
    (target + shift) + (reference - shift) = target + reference := by ring

/-- The calibrated line deficit subtracts the measured compensator,
boundary and recoil contributions before transferring the separate weak gap. -/
theorem lower_from_two_readings (line upper lower ref boundary recoil gap : ℚ)
    (line_balance : line = upper + ref + boundary + recoil)
    (weak_comparison : gap = lower - upper) :
    lower = line - ref - boundary - recoil + gap := by linarith

end ReciprocalSeam.VacuumReference
