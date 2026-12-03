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

/-- The two comparison records and all measured field and other changes
are unchanged by shifting the excess energies of both weak tags and the
receiving reference together. Work is positive out of the apparatus. -/
theorem delivery_common_shift (upper lower reservoir field other shift : ℚ) :
    ((upper + shift) - (reservoir + shift) - field - other,
      (lower + shift) - (upper + shift)) =
    (upper - reservoir - field - other, lower - upper) := by
  apply Prod.ext <;> ring

/-- An independently measured loading cost for the receiving reference
allocates the complete delivery work balance to the source. Upper, lower
and reservoir energies here are all excesses above their own vacant readings. -/
theorem lower_from_delivery (upper lower reservoir field other workOut gap : ℚ)
    (delivery : workOut + reservoir + field + other = upper)
    (weak_comparison : gap = lower - upper) :
    lower = workOut + reservoir + field + other + gap := by linarith

end ReciprocalSeam.VacuumReference
